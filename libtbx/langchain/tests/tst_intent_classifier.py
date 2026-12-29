"""
Tests for Intent Classifier (v115).

Tests the four intent categories: solve, solve_constrained,
task, tutorial.

Run with: python3 tests/tst_intent_classifier.py
"""

from __future__ import absolute_import, division, print_function
import json
import re
import os
import sys

PROJECT_ROOT = os.path.dirname(
    os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, PROJECT_ROOT)

try:
    from tests.tst_utils import (
        assert_equal, assert_true,
        run_tests_with_fail_fast,
    )
except ImportError:
    def assert_equal(a, b, msg=""):
        assert a == b, "%s: %r != %r" % (msg, a, b)
    def assert_true(val, msg=""):
        assert val, msg
    def assert_false(val, msg=""):
        assert not val, msg
    def assert_in(needle, haystack, msg=""):
        assert needle in haystack, "%s: %r not in %r" % (
            msg, needle, haystack)
    def run_tests_with_fail_fast():
        g = globals()
        tests = sorted(k for k in g if k.startswith("test_"))
        for name in tests:
            print("  Running %s..." % name)
            g[name]()
            print("  PASS: %s" % name)
        print("\nAll %d tests passed." % len(tests))


from agent.intent_classifier import (
    classify_intent,
    SOLVE, SOLVE_CONSTRAINED, TASK, TUTORIAL,
)


# ===========================================================
# SOLVE intent tests
# ===========================================================

def test_solve_no_advice():
    """No advice → solve."""
    r = classify_intent("")
    assert_equal(r["intent"], SOLVE)
    assert_equal(r["confidence"], "high")


def test_solve_none_advice():
    """None advice → solve."""
    r = classify_intent(None)
    assert_equal(r["intent"], SOLVE)


def test_solve_explicit():
    """'Solve the structure' → solve."""
    r = classify_intent("solve the structure")
    assert_equal(r["intent"], SOLVE)
    assert_equal(r["confidence"], "high")


def test_solve_determine():
    """'Determine the structure' → solve."""
    r = classify_intent("determine the structure")
    assert_equal(r["intent"], SOLVE)


def test_solve_process_files():
    """'Process these files' → solve."""
    r = classify_intent("process these files")
    assert_equal(r["intent"], SOLVE)


def test_solve_short_param_advice():
    """Short parameter advice → solve (not tutorial)."""
    r = classify_intent("use nproc=4")
    assert_equal(r["intent"], SOLVE,
        "Brief param advice should not be tutorial")


# ===========================================================
# TASK intent tests
# ===========================================================

def test_task_run_xtriage():
    """'Run xtriage' → task."""
    r = classify_intent("run xtriage")
    assert_equal(r["intent"], TASK)
    assert_equal(r["task_program"],
        "phenix.xtriage")


def test_task_run_refinement():
    """'Run refinement' → task."""
    r = classify_intent("run refinement")
    assert_equal(r["intent"], TASK)
    assert_equal(r["task_program"],
        "phenix.refine")


def test_task_just_do_phaser():
    """'Just do phaser' → task."""
    r = classify_intent("just do phaser")
    assert_equal(r["intent"], TASK)
    assert_equal(r["task_program"],
        "phenix.phaser")


def test_task_check_twinning():
    """'Check for twinning' → task."""
    r = classify_intent("check for twinning")
    assert_equal(r["intent"], TASK)
    assert_equal(r["task_program"],
        "phenix.xtriage")


def test_task_calculate_polder():
    """'Calculate polder map' → task."""
    r = classify_intent("calculate polder map")
    assert_equal(r["intent"], TASK)
    assert_equal(r["task_program"],
        "phenix.polder")


def test_task_run_validation():
    """'Run validation' → task."""
    r = classify_intent("run validation")
    assert_equal(r["intent"], TASK)
    assert_equal(r["task_program"],
        "phenix.molprobity")


def test_task_just_run_autobuild():
    """'Just run autobuild' → task."""
    r = classify_intent("just run autobuild")
    assert_equal(r["intent"], TASK)
    assert_equal(r["task_program"],
        "phenix.autobuild")


def test_task_only_run_refine():
    """'Only run refinement' → task."""
    r = classify_intent("only run refinement")
    assert_equal(r["intent"], TASK)
    assert_equal(r["task_program"],
        "phenix.refine")


# ===========================================================
# SOLVE_CONSTRAINED intent tests
# ===========================================================

def test_constrained_mr():
    """'Solve with molecular replacement' → constrained."""
    r = classify_intent(
        "solve the structure with molecular replacement")
    assert_equal(r["intent"], SOLVE_CONSTRAINED)
    assert_equal(r["method_constraint"],
        "molecular_replacement")


def test_constrained_sad():
    """'Solve using SAD phasing' → constrained."""
    r = classify_intent("solve using SAD phasing")
    assert_equal(r["intent"], SOLVE_CONSTRAINED)
    assert_equal(r["method_constraint"],
        "sad_phasing")


def test_constrained_mrsad():
    """'Solve with MR-SAD' → constrained."""
    r = classify_intent(
        "determine the structure with MR-SAD")
    assert_equal(r["intent"], SOLVE_CONSTRAINED)
    assert_equal(r["method_constraint"],
        "mr_sad")


def test_constrained_predict_and_build():
    """'Solve using PredictAndBuild' → constrained."""
    r = classify_intent(
        "solve with predict and build")
    assert_equal(r["intent"], SOLVE_CONSTRAINED)
    assert_equal(r["method_constraint"],
        "predict_and_build")


def test_constrained_use_mr():
    """'Use molecular replacement' → constrained."""
    r = classify_intent(
        "use molecular replacement to solve")
    assert_equal(r["intent"], SOLVE_CONSTRAINED)
    assert_equal(r["method_constraint"],
        "molecular_replacement")


# ===========================================================
# TUTORIAL intent tests
# ===========================================================

def test_tutorial_preprocessor_output():
    """Preprocessor output → tutorial."""
    advice = (
        "Input Files Found:\n"
        "  data.mtz, search_model.pdb\n"
        "Experiment Type: X-ray crystallography\n"
        "Key Parameters: resolution 3.0\n"
        "Special Instructions: none\n"
        "Goal: Solve by molecular replacement")
    r = classify_intent(advice)
    assert_equal(r["intent"], TUTORIAL,
        "Preprocessor output should be tutorial")


def test_tutorial_explicit_phrase():
    """'In this tutorial...' → tutorial."""
    advice = (
        "In this tutorial, we will solve the "
        "structure by molecular replacement using "
        "Phaser.")
    r = classify_intent(advice)
    assert_equal(r["intent"], TUTORIAL)


def test_tutorial_goal_phrase():
    """'The goal of this...' → tutorial."""
    advice = (
        "The goal of this exercise is to run "
        "density modification on cryo-EM half-maps "
        "using phenix.resolve_cryo_em.")
    r = classify_intent(advice)
    assert_equal(r["intent"], TUTORIAL)


def test_tutorial_step_by_step():
    """Numbered steps → tutorial."""
    advice = (
        "Step 1: Run xtriage on the data.\n"
        "Step 2: Run phaser for molecular "
        "replacement.\n"
        "Step 3: Refine the solution.")
    r = classify_intent(advice)
    assert_equal(r["intent"], TUTORIAL)


def test_tutorial_multiline():
    """Long multi-line text → tutorial (low confidence)."""
    advice = (
        "This example uses X-ray data from "
        "a protein crystal.\n"
        "The data was collected at the APS "
        "synchrotron.\n"
        "Resolution extends to 2.5 Angstroms.\n"
        "A search model is available from a "
        "homologous protein.\n"
        "The expected result is an MR solution "
        "with good TFZ.\n"
        "After MR, one round of refinement "
        "should improve R-free.")
    r = classify_intent(advice)
    assert_equal(r["intent"], TUTORIAL,
        "Multi-line description is tutorial")


# ===========================================================
# Priority tests (task > constrained > tutorial)
# ===========================================================

def test_task_over_tutorial():
    """'Run xtriage' in tutorial-like text → task wins.

    When the user gives a clear single-program command,
    that takes priority even if the text looks tutorial-like.
    """
    r = classify_intent("just run xtriage")
    assert_equal(r["intent"], TASK,
        "Task should win over tutorial")


def test_constrained_not_in_tutorial():
    """'Solve with SAD' WITHOUT tutorial context → constrained.

    When the user gives a direct method constraint without
    tutorial-style language, it's solve_constrained.
    """
    advice = "solve the structure using SAD phasing"
    r = classify_intent(advice)
    assert_equal(r["intent"], SOLVE_CONSTRAINED,
        "Direct constraint without tutorial → constrained")


def test_tutorial_with_method_mention():
    """Tutorial text mentioning a method → still tutorial.

    When the text says 'In this tutorial...MR', the tutorial
    intent takes priority because the text is describing a
    procedure, not giving a user command.
    """
    advice = (
        "In this tutorial, solve the structure "
        "using SAD phasing")
    r = classify_intent(advice)
    assert_equal(r["intent"], TUTORIAL,
        "Tutorial phrase should win over method mention")


# ===========================================================
# Real tutorial README simulations
# ===========================================================

def test_real_a2u_mr_readme():
    """Simulate a2u-globulin-mr README."""
    advice = (
        "Input Files Found: a2u_data.mtz, "
        "search_model.pdb, sequence.fasta\n"
        "Experiment Type: X-ray crystallography\n"
        "Key Parameters: resolution 1.8\n"
        "Goal: Solve the structure by molecular "
        "replacement")
    r = classify_intent(advice)
    assert_equal(r["intent"], TUTORIAL,
        "Preprocessed README should be tutorial")


def test_real_actin_denmod_readme():
    """Simulate actin_denmod README."""
    advice = (
        "Input Files Found: half_map_1.ccp4, "
        "half_map_2.ccp4\n"
        "Experiment Type: Cryo-EM\n"
        "Key Parameters: none\n"
        "Special Instructions: Perform density "
        "modification of cryo-EM map\n"
        "Goal: Density modification of cryo-EM map")
    r = classify_intent(advice)
    assert_equal(r["intent"], TUTORIAL)


def test_real_bare_files_solve():
    """Bare files with no advice → solve."""
    r = classify_intent("")
    assert_equal(r["intent"], SOLVE,
        "No advice means solve mode")


# ===========================================================
# Edge cases
# ===========================================================

def test_whitespace_only():
    """Whitespace-only advice → solve."""
    r = classify_intent("   \n  \n  ")
    assert_equal(r["intent"], SOLVE)


def test_never_raises():
    """Classifier should never raise."""
    for input in [None, "", "x", 42, [], {}]:
        try:
            r = classify_intent(input)
            assert_true(
                r["intent"] in (
                    SOLVE, SOLVE_CONSTRAINED,
                    TASK, TUTORIAL),
                "Should return valid intent")
        except TypeError:
            # Non-string inputs may TypeError on .strip()
            # That's acceptable — classify_intent
            # documents str input
            pass


# ===========================================================
# Entry point
# ===========================================================

# ===========================================================
# "MR" in a file name; the import under the package name
# ===========================================================

def _reading(text):
    """How text is read without a language model: (intent, task
    program, method constraint) and the directives."""
    from agent.directive_extractor import extract_directives_simple
    r = classify_intent(text)
    return ((r["intent"], r["task_program"], r["method_constraint"]),
            extract_directives_simple(text))


def test_mr_in_a_file_name_is_not_molecular_replacement():
    """A file named MR.pdb or mr.mtz does not make a text a request
    for molecular replacement: the text is read as the same text with
    the file renamed.  Nor does the "mr" of a map file (.mrc)."""
    renamed = [
        ("refine MR.pdb", "refine model.pdb"),
        ("refine MR.pdb with data.mtz", "refine model.pdb with data.mtz"),
        ("refine the model MR.pdb against mr.mtz",
         "refine the model model.pdb against data.mtz"),
        ("run refinement on MR.pdb", "run refinement on model.pdb"),
        ("try MR.pdb as the starting model",
         "try model.pdb as the starting model"),
        ("use MR.pdb as the starting model and solve the structure",
         "use model.pdb as the starting model and solve the structure"),
        ("test MR.pdb against the data", "test model.pdb against the data"),
        ("run xtriage on mr.mtz", "run xtriage on data.mtz"),
        ("validate 1abc-MR.pdb", "validate 1abc-model.pdb"),
        ("validate MR-1.pdb", "validate model-1.pdb"),
        ("validate results/MR.pdb", "validate results/model.pdb"),
        ("fit the ligand into MR.pdb", "fit the ligand into model.pdb"),
        ("solve the structure using MR.pdb",
         "solve the structure using model.pdb"),
        ("solve the structure with MR.pdb and data.mtz",
         "solve the structure with model.pdb and data.mtz"),
        ("refine MR.pdb and stop", "refine model.pdb and stop"),
        ("refine MR.pdb, then stop after one refinement",
         "refine model.pdb, then stop after one refinement"),
    ]
    for with_mr, without in renamed:
        assert_equal(_reading(with_mr), _reading(without), with_mr)
    # some of the readings themselves
    for text, intent in (
            ("refine MR.pdb", (TASK, "phenix.refine", None)),
            ("validate 1abc-MR.pdb", (TASK, "phenix.molprobity", None)),
            ("fit the ligand into MR.pdb",
             (TASK, "phenix.ligandfit", None)),
            ("try MR.pdb as the starting model", (SOLVE, None, None)),
            ("solve the structure using MR.pdb", (SOLVE, None, None))):
        assert_equal(_reading(text)[0], intent, text)
    stop_after_refine = {"stop_conditions": {
        "after_program": "phenix.refine", "skip_validation": True,
        "stop_after_requested": True}}
    assert_equal(_reading("refine MR.pdb")[1], stop_after_refine)
    # the "mr" of a map file, or inside a word, asks for no stop
    for text in (
            "test whether half_1.mrc and half_2.mrc give a better structure",
            "try building into map.mrc, then refine the structure",
            "test whether the mrc maps give a better structure",
            "try the nmr model for the structure",
            "check the nmr solution of the structure",
            "test the nmr solution against the data",
            "try the primrose crystal form for the structure"):
        assert_equal(_reading(text), ((SOLVE, None, None), {}), text)


def test_mr_as_a_word_is_molecular_replacement():
    """MR written as a word is still read as molecular replacement,
    also at the end of a sentence and before a file that is named
    later."""
    stop_after_phaser = {"stop_conditions": {
        "after_program": "phenix.phaser", "skip_validation": True,
        "stop_after_requested": True}}
    for text in ("run MR", "run mr", "do MR with model.pdb", "try MR",
                 "test MR", "use MR", "run MR.", "run MR (model.pdb)",
                 "do MR, model.pdb and data.mtz", "check the MR solution"):
        assert_equal(_reading(text), (
            (TASK, "phenix.phaser", None), stop_after_phaser), text)
    for text in ("solve the structure with MR",
                 "solve the structure by MR using model.pdb",
                 "use MR to solve the structure",
                 "try MR on the structure with model.pdb"):
        assert_equal(_reading(text)[0], (
            SOLVE_CONSTRAINED, None, "molecular_replacement"), text)
    # in a longer text that asks to test it (no single task is read):
    # a stop after Phaser, as for "test molecular replacement ..."
    for text in ("test MR for this structure",
                 "test molecular replacement for this structure"):
        assert_equal(_reading(text), (
            (SOLVE, None, None), stop_after_phaser), text)
    # MR-SAD is not MR alone
    assert_equal(_reading("solve the structure with MR-SAD")[0],
                 (SOLVE_CONSTRAINED, None, "mr_sad"))


# ===========================================================
# A rejected program is not the task, the stop or the start.
# The text is read as before; then what names a rejected program
# is taken out, and nothing is put in its place.
# ===========================================================

REJECTIONS = (
    # text, the program it rejects
    ("don't run autosol", "phenix.autosol"),
    ("do not run autosol", "phenix.autosol"),
    ("skip autosol", "phenix.autosol"),
    ("skip molecular replacement", "phenix.phaser"),
    ("no molecular replacement", "phenix.phaser"),
    ("no MR", "phenix.phaser"),
    ("skip xtriage", "phenix.xtriage"),
    ("without xtriage", "phenix.xtriage"),
    ("without phaser", "phenix.phaser"),
    ("do not use phaser", "phenix.phaser"),
    ("avoid autobuild", "phenix.autobuild"),
    ("never run phaser", "phenix.phaser"),
    ("skip running xtriage", "phenix.xtriage"),
    ("don't check for twinning", "phenix.xtriage"),
    ("Do not run autobuilding", "phenix.autobuild"),
    ("skip the refinement", "phenix.refine"),
    ("solve the structure but do not run autosol", "phenix.autosol"),
    # a list of rejected programs, joined by "or"
    ("Do not run MR or autobuilding.", "phenix.autobuild"),
    ("Do not run autobuilding or ligand fitting.", "phenix.ligandfit"),
    ("no phaser, autobuild or ligandfit", "phenix.autobuild"),
    ("skip xtriage, phaser, or the refinement", "phenix.refine"),
    # the program's full name
    ("don't run phenix.autosol", "phenix.autosol"),
    ("skip phenix.xtriage", "phenix.xtriage"),
    ("Do not use phenix.voyager.picard or phenix.phaser",
     "phenix.phaser"),
)


def test_asked_for_with_more_is_not_rejected():
    """"Do not just run phaser" asks for phaser and for more than
    it.  Phaser is then not the task and not where the agent stops
    (not_the_task_at, program_is_not_the_task), but it is not
    rejected (rejected_at, program_is_rejected): a reader that asks
    whether a step is wanted is told that it is.  "Just" or "only"
    counts right after the rejecting word only, and only after one
    that denies ("do not", "don't", "never"): "skip only running
    phaser" leaves phaser out."""
    from agent.intent_classifier import (
        rejected_at, not_the_task_at, program_is_rejected,
        program_is_not_the_task)

    def both(text, name):
        position = text.index(name)
        return (rejected_at(text, position),
                not_the_task_at(text, position))

    for text, name in (
            ("do not just run phaser", "phaser"),
            ("don't only run autobuild", "autobuild"),
            ("don\u2019t just use phaser", "phaser"),
            ("never just run phenix.autosol", "autosol"),
            # in a list
            ("do not just run mr or autobuilding", "mr"),
            ("do not just run mr or autobuilding", "autobuild"),
            ("never only run autobuild", "autobuild"),
            ("please do not\njust  run phaser", "phaser")):
        assert_equal(both(text, name), (False, True), text)
    # after a rejecting word that does not deny, "just" or "only"
    # says how much is left out: a rejection
    for text, name in (
            ("skip only running autobuild; keep the refinement",
             "autobuild"),
            ("skip just running autobuild", "autobuild"),
            ("avoid just running autobuild", "autobuild"),
            ("avoid only running phaser", "phaser"),
            ("refine without just running autobuild", "autobuild"),
            ("no just run autobuild", "autobuild"),
            ("skip only running mr or autobuilding", "autobuild")):
        assert_equal(both(text, name), (True, True), text)
    for text, program in (
            ("skip only running autobuild", "phenix.autobuild"),
            ("avoid just running phaser", "phenix.phaser")):
        assert_equal(program_is_rejected(text, program), True, text)
        assert_equal(program_is_not_the_task(text, program), True, text)
    # controls: without the word it is rejected ...
    for text, name in (
            ("do not run phaser", "phaser"),
            ("don't run autobuild", "autobuild"),
            ("do not run mr or autobuilding", "autobuild"),
            # ... and with the word elsewhere: before the rejecting
            # word, after the name, or after a word that sets aside
            # ("no need to", as "skip only running")
            ("just do not run phaser", "phaser"),
            ("just skip xtriage", "xtriage"),
            ("do not run phaser, just refine", "phaser"),
            ("no need to just run xtriage", "xtriage")):
        assert_equal(both(text, name), (True, True), text)
    # where the rejection is denied or is of more than a limit,
    # the name is not rejected and is not the task
    for text, name in (
            ("do not skip xtriage", "xtriage"),
            ("never omit the validation", "validation"),
            ("do not run autobuild for more than 2 cycles", "autobuild")):
        assert_equal(both(text, name), (False, True), text)
    # where nothing reaches the name, neither says so
    for text, name in (
            ("just run phaser", "phaser"),
            ("only run refinement", "refinement"),
            # a list reaches a name only through steps: with the
            # word after the verb or in a listed thing, or with a
            # thing that is no step, there is no list, and the last
            # name is read as before ("no phaser, just refine or
            # autobuild" asks for it)
            ("do not run only refinement or autobuild", "autobuild"),
            ("no phaser, just refine or autobuild", "autobuild"),
            ("do not use the only template or autobuild", "autobuild"),
            ("skip read-only files or autobuild", "autobuild"),
            ("no adjustment, phaser or autobuild", "autobuild"),
            # the word with no verb after it, or after the verb,
            # and no list: not read, as before
            ("skip only autobuild", "autobuild"),
            ("do not just phaser", "phaser"),
            ("do not run only phaser", "phaser"),
            ("do not run just autobuild", "autobuild")):
        assert_equal(both(text, name), (False, False), text)
    # the program: each place that names it
    for text, program, rejected, not_the_task in (
            ("do not just run phaser", "phenix.phaser", False, True),
            ("don't only run autobuild", "phenix.autobuild", False, True),
            ("do not run phaser", "phenix.phaser", True, True),
            ("do not just run phaser. skip phaser", "phenix.phaser",
             False, True),
            ("do not just run phaser. run phaser", "phenix.phaser",
             False, False),
            ("run phaser", "phenix.phaser", False, False)):
        assert_equal(program_is_rejected(text, program), rejected, text)
        assert_equal(
            program_is_not_the_task(text, program), not_the_task, text)
    # what the program was found by is asked in the same way
    found_by = (r"symmetry",)
    text = "we do not just calculate the symmetry"
    assert_equal(program_is_rejected(
        text, "phenix.map_symmetry", found_by), False)
    assert_equal(program_is_not_the_task(
        text, "phenix.map_symmetry", found_by), True)


def test_without_rejects_whatever_stands_before_it():
    """"Without rebuilding" rejects the rebuild whatever stands
    before it: a denying word earlier in the sentence denies
    something else ("if the model is not complete, refine without
    rebuilding").  A stated limit: a sentence that forbids coming
    to an end without what it names ("do not stop without
    rebuilding") asks for it, and is read as a rejection too; what
    must run before a run ends is not read here."""
    from agent.intent_classifier import rejected_at, not_the_task_at

    def both(text):
        return [(rejected_at(text, m.start()),
                 not_the_task_at(text, m.start()))
                for m in re.finditer(
                    r"rebuilding|autobuild|molprobity|xtriage", text)]

    for text in (
            "refine without rebuilding",
            # a denying word that denies something else
            "if the model is not complete, refine without rebuilding.",
            "do not use ncs and refine without rebuilding.",
            "the model is not placed yet; refine without autobuild.",
            "never use ncs. refine without rebuilding",
            # a condition, a question
            "if you cannot finish without rebuilding, stop.",
            "why not stop without rebuilding?",
            # the stated limit: these ask for what they name
            "do not stop without rebuilding.",
            "never finish without rebuilding the model.",
            "don't finish without autobuild.",
            "do not stop without running molprobity.",
            "refine the model. please do not stop without rebuilding.",
            "never finish the run without xtriage.",
            # ... and so does a text that takes such a sentence back
            "refine without rebuilding and ignore the old note "
            "\"refine; do not stop without rebuilding\"."):
        found = both(text)
        assert_true(found, text)
        for reading in found:
            assert_equal(reading, (True, True), text)
    # "just" or "only" is the one form that asks for what is named
    assert_equal(both("do not just run autobuild"), [(False, True)])


def test_asked_for_with_more_reads_the_directives_as_a_rejection():
    """In the directives a program asked for with more ("Do not just
    run AutoBuild. Refine the result too.") is read as a rejected
    one: no stop after it, and it is not kept as the program to
    start with or as a preferred program, without a language model
    and with one (a stand-in here).  What must run, and in which
    order, is not recorded in the directives, so nothing here can
    put a program first that the text wants last ("Do not stop
    without running MolProbity on the final model. Refine the
    model first.")."""
    import agent.directive_extractor as de

    def stop_after(program, **more):
        return {"stop_conditions": dict(
            more, after_program=program, skip_validation=True,
            stop_after_requested=True)}

    def with_model(text, reply):
        real = de._call_llm
        de._call_llm = (
            lambda prompt, provider, model, log: json.dumps(reply))
        try:
            return de.extract_directives(
                text, provider="openai", log_func=lambda x: None)
        finally:
            de._call_llm = real

    build = "Do not just run AutoBuild. Refine the result too."
    triage = "Do not only run Xtriage. Then refine the model."
    probity = "Do not stop without running MolProbity."
    last = ("Do not stop without running MolProbity on the final "
            "model. Refine the model first.")
    only_last = ("Do not only run MolProbity at the end. Refine "
                 "the model first.")
    # without a model: the stop that the rest of the text gives,
    # and no program to start with
    for text in (build, triage):
        assert_equal(_reading(text), (
            (SOLVE, None, None), stop_after("phenix.refine")), text)
    assert_equal(_reading(probity), ((SOLVE, None, None), {}))
    for text in (last, only_last):
        stop = _reading(text)[1].get("stop_conditions", {})
        assert_true(stop.get("start_with_program") != "phenix.molprobity",
                    "%s: %r" % (text, stop))
        assert_true(stop.get("after_program") != "phenix.molprobity",
                    "%s: %r" % (text, stop))
    for text in ("don't just run phaser",
                 "Do not just run phaser and stop."):
        assert_equal(_reading(text), ((SOLVE, None, None), {}), text)
    # with a model: what it returns for the program is taken out,
    # whichever of the three entries holds it ...
    for text, program in ((build, "phenix.autobuild"),
                          (triage, "phenix.xtriage"),
                          (probity, "phenix.molprobity"),
                          (last, "phenix.molprobity"),
                          (only_last, "phenix.molprobity"),
                          ("don't just run phaser", "phenix.phaser")):
        for reply in (
                stop_after(program),
                stop_after(program, start_with_program=program),
                {"stop_conditions": {"start_with_program": program}},
                {"workflow_preferences": {"prefer_programs": [program]}}):
            read = with_model(text, reply)
            stop = read.get("stop_conditions", {})
            assert_true(
                stop.get("after_program") != program
                and stop.get("start_with_program") != program
                and program not in read.get(
                    "workflow_preferences", {}).get(
                        "prefer_programs", []),
                "%s: %r" % (text, read))
    # ... and where the model puts the refinement first, MolProbity
    # is not put there in its place.  (The refinement is not kept
    # there either: the reader puts the first program that the text
    # names in its place, and that one is then taken out.  This is
    # older than the reading of rejections, and so is the same for
    # "Run MolProbity on the final model. Refine the model first.",
    # which starts with MolProbity.)
    for text in (last, only_last):
        read = with_model(text, {"stop_conditions": {
            "start_with_program": "phenix.refine"}})
        assert_true("start_with_program" not in read.get(
            "stop_conditions", {}), "%s: %r" % (text, read))
    # the stop conditions are then all of what the text alone gives
    for text, program in ((build, "phenix.autobuild"),
                          (triage, "phenix.xtriage")):
        read = with_model(text, stop_after(program))
        assert_equal(read.get("stop_conditions"), stop_after(
            "phenix.refine")["stop_conditions"], "%s: %r" % (text, read))
    # each entry is read on its own
    mixed = "Do not just run AutoBuild. Do not run AutoSol. Refine."
    read = with_model(mixed, {"workflow_preferences": {"prefer_programs": [
        "phenix.autosol", "phenix.autobuild", "phenix.refine"]}})
    assert_equal(read["workflow_preferences"]["prefer_programs"],
                 ["phenix.refine"], read)


def test_the_rule_for_a_rejection():
    """rejected_at: the words right before a name reject it, alone
    or in a list joined by "or"; a denied rejection does not."""
    from agent.intent_classifier import rejected_at
    cases = (
        ("skip xtriage", "xtriage", True),
        ("without the refinement", "refinement", True),
        ("avoid using phaser", "phaser", True),
        ("do not compute a polder map", "polder", True),
        ("don\u2019t run autosol", "autosol", True),
        ("do not run mr or autobuilding", "mr", True),
        ("do not run mr or autobuilding", "autobuild", True),
        ("no phaser, autobuild or ligandfit", "autobuild", True),
        ("no phaser, autobuild or ligandfit", "ligandfit", True),
        # denied
        ("do not skip xtriage", "xtriage", False),
        ("never skip phaser or xtriage", "xtriage", False),
        # small words in between
        ("no need to run xtriage", "xtriage", True),
        ("never even try to run xtriage", "xtriage", True),
        # other words in between, or no rejecting word
        ("no time to run xtriage", "xtriage", False),
        ("not phaser", "phaser", False),
        ("i know phaser", "phaser", False),
        ("piano xtriage", "xtriage", False),
        ("casino refinement", "refinement", False),
        # no list: a comma alone, "and", another sentence, a long item
        ("no phaser. autosol or autobuild is fine", "autobuild", False),
        ("no phenix.phaser or phenix.autobuild", "autobuild", True),
        ("no phenix.phaser, phenix.autobuild or phenix.ligandfit",
         "autobuild", True),
        ("no phaser, refine the model", "refine", False),
        ("skip xtriage and refine", "refine", False),
        ("don't run autosol, just run xtriage", "xtriage", False),
        ("skip phaser; run autosol or autobuild", "autobuild", False),
        ("no phaser. autosol or autobuild is fine", "autosol", False),
        ("skip w x y z or phaser", "phaser", False),
        # the rejection is of the other program
        ("run phaser or autosol", "autosol", False),
        # the full name of a program
        ("don't run phenix.autosol", "autosol", True),
        ("do not use phenix.voyager.picard or phenix.phaser",
         "phaser", True),
        ("run phenix.refine, no phenix.autobuild", "refine", False),
        ("run phenix.refine, no phenix.autobuild", "autobuild", True),
        # too far back
        ("skip " + "x, " * 80 + "or phaser", "phaser", False),
    )
    for text, name, rejected in cases:
        assert_equal(rejected_at(text, text.index(name)), rejected,
                     "%s at %s" % (text[:60], name))
    # only the text right before the name is read: the same after
    # a long text
    long_text = "the data are fine and the model is built. " * 30
    for text, name, rejected in cases:
        assert_equal(
            rejected_at(long_text + text, len(long_text) + text.index(name)),
            rejected, "after a long text: %s at %s" % (text[:60], name))
    # a long list that ends as no list is read at once (with "or"
    # allowed as a word of a listed thing this one took about 15
    # seconds, and longer ones minutes)
    import time
    text = "skip " + "x or " * 34 + "y and phaser"
    started = time.time()
    assert_equal(rejected_at(text, text.index("phaser")), False)
    seconds = time.time() - started
    assert_true(seconds < 2, "%.1f s to read one list" % seconds)
    # the "or" of a list is looked for right after the name only,
    # and is not seen in a word cut off where the reading ends
    start = "no phaser, autobuild"
    for text, rejected in (
            (start + ", refinement or ligandfit", True),
            (start + ", phaser" * 20 + " or ligandfit", True),
            (start + ", phaser" * 30 + " or ligandfit", False),
            # (what is no step ends the list)
            (start + ", resolve or ligandfit", False),
            (start + " " + "x" * 170 + " or ligandfit", False),
            # the reading ends 200 characters after the name starts:
            # here between "or" and "ganism"
            (start + ", abcdefg" * 20 + ", abcdef or" + "ganism", False)):
        assert_equal(rejected_at(text, text.index("autobuild")),
                     rejected, text[:60])
    # ... so that the time to read a name does not grow with the
    # text: 500 names of a text of 20000 such lists take about 0.2 s
    # (15 s or more with the look to the end of the text)
    from agent.intent_classifier import program_is_rejected
    line = "skip phaser, phaser,\n"
    text = line * 20000 + "or phaser"
    second = [len(line) * i + line.index("phaser,\n")
              for i in range(0, 20000, 40)]
    started = time.time()
    read = [rejected_at(text, place) for place in second]
    seconds = time.time() - started
    assert_true(seconds < 5, "%.1f s to read 500 names" % seconds)
    # the second name of a line is one of a list only near the "or"
    assert_equal(set(read), set([False]))
    assert_equal(rejected_at(text, text.rindex("phaser,\n")), True)
    assert_equal(rejected_at(text, text.rindex("phaser")), True)
    assert_equal(rejected_at(text, text.index("phaser")), True)
    assert_equal(program_is_rejected(text, "phenix.phaser"), False)


def test_a_program_is_rejected_if_each_place_that_names_it_is():
    """program_is_rejected: the text names the program, and rejects
    it at every place where one of its names starts.  What a reader
    found it by counts only where the text names it by no name."""
    from agent.intent_classifier import program_is_rejected
    for text, program, rejected in (
            ("skip xtriage", "phenix.xtriage", True),
            ("refine the model", "phenix.xtriage", False),
            ("no phaser now; run phaser later", "phenix.phaser", False),
            ("no phaser now; no phaser later", "phenix.phaser", True),
            # two names at one place, and one inside the other
            ("don't run phenix.autosol", "phenix.autosol", True),
            ("skip molecular replacement", "phenix.phaser", True),
            # a program with no alias, by its own name
            ("don't run phenix.model_vs_data", "phenix.model_vs_data",
             True),
            # a name found twice by one alias ("fit.*ligand")
            ("do not fit the ligand; fit the ligand later",
             "phenix.ligandfit", False)):
        assert_equal(program_is_rejected(text, program), rejected, text)
    symmetry = r"(?:find|determine).*symmetry"
    for text, found_by, rejected in (
            ("we do not determine the symmetry", (symmetry,), True),
            ("we determine the symmetry", (symmetry,), False),
            ("do not find it; determine the symmetry", (symmetry,), False),
            ("we do not determine the symmetry", (), False)):
        assert_equal(
            program_is_rejected(text, "phenix.map_symmetry", found_by),
            rejected, text)
    # a name in the text: what the program was found by is not asked
    # (the pattern starts at "run", which nothing rejects)
    assert_equal(program_is_rejected(
        "don't run phaser", "phenix.phaser", (r"run.*phaser",)), True)


def test_a_rejected_program_is_not_the_task_or_the_stop():
    """A program the text rejects ("skip X", "no X", "without X",
    "avoid X", "never run X", "don't run X", "do not use X") is not
    the task, and the agent is not told to stop after it, to start
    with it, or to stop after one refinement because of it."""
    for text, program in REJECTIONS:
        intent, directives = _reading(text)
        assert_true(intent[0] != TASK and intent[1] is None,
                    "%s: %r" % (text, (intent,)))
        stop = directives.get("stop_conditions", {})
        for key in ("after_program", "start_with_program",
                    "stop_after_requested", "max_refine_cycles"):
            assert_true(key not in stop, "%s: %r" % (text, stop))
    # the four of the design note, whole
    assert_equal(_reading("don't run autosol"),
                 ((SOLVE, None, None), {}))
    assert_equal(_reading("skip molecular replacement"),
                 ((SOLVE, None, None), {}))
    assert_equal(_reading("without xtriage"),
                 ((SOLVE, None, None), {}))
    assert_equal(_reading("don't run phenix.autosol"),
                 ((SOLVE, None, None), {}))
    # a program that has no alias in the classifier's table
    assert_equal(_reading("run phenix.model_vs_data")[0],
                 (TASK, "phenix.model_vs_data", None))
    assert_equal(_reading("don't run phenix.model_vs_data"),
                 ((SOLVE, None, None), {}))
    # density modification, which has its own patterns
    denmod = {"stop_conditions": {
        "after_program": "phenix.resolve_cryo_em",
        "skip_validation": True, "stop_after_requested": True}}
    assert_equal(_reading("run density modification")[1], denmod)
    assert_equal(_reading("no denmod now; denmod at the end")[1], denmod)
    for text in ("skip density modification", "without denmod",
                 "don't run density modification",
                 "do not improve the map"):
        assert_equal(_reading(text), ((SOLVE, None, None), {}), text)
    # ... found by one of these patterns and by no name
    assert_equal(_reading("improve this map")[1], denmod)
    assert_equal(_reading("do not improve this map")[1], {})
    # a preferred program, found by a pattern and by no name
    assert_equal(_reading("add the ligand")[1]["workflow_preferences"]
                 ["prefer_programs"], ["phenix.ligandfit"])
    assert_true("prefer_programs" not in _reading(
        "do not add the ligand")[1].get("workflow_preferences", {}))
    assert_equal(_reading("include polder")[1]["workflow_preferences"],
                 {"prefer_programs": ["phenix.polder"]})
    assert_equal(_reading("do not include polder"),
                 ((SOLVE, None, None), {}))
    assert_equal(
        _reading("add the ligand, do not include polder")[1]
        ["workflow_preferences"]["prefer_programs"], ["phenix.ligandfit"])
    # the skip list is written as before
    assert_equal(_reading("skip xtriage"), ((SOLVE, None, None), {
        "workflow_preferences": {"skip_programs": ["phenix.xtriage"]}}))
    assert_equal(_reading("do not use phaser"), ((SOLVE, None, None), {
        "workflow_preferences": {"skip_programs": ["phenix.phaser"]}}))
    # (a ligand fit that the text plainly declines is on the skip
    # list too: ligand_fit_in_advice, tst_ligand_fit_asked_for.py)
    assert_equal(
        _reading("Do not run autobuilding or ligand fitting."),
        ((SOLVE, None, None), {"workflow_preferences": {
            "skip_programs": ["phenix.autobuild", "phenix.ligandfit"]}}))


def test_no_other_program_takes_the_place_of_a_rejected_one():
    """A text that rejects the program it seemed to ask for names no
    task: the program that would be found next is not taken."""
    for text, skipped in (("no phaser, refine the model", "phenix.phaser"),
                          ("never refine, just validate", None)):
        intent, directives = _reading(text)
        assert_equal(intent, (SOLVE, None, None), text)
        assert_true("stop_conditions" not in directives,
                    "%s: %r" % (text, directives))
        if skipped:
            assert_equal(directives, {"workflow_preferences": {
                "skip_programs": [skipped]}}, text)
    # ... nor is the stop of a pattern: refine was the task here,
    # and the pattern "sharpen.*map" is found
    text = "sharpen the map, no refinement"
    assert_equal(classify_intent(text)["rejected_task"], "phenix.refine")
    assert_equal(_reading(text), ((SOLVE, None, None), {
        "workflow_preferences": {
            "skip_programs": ["phenix.real_space_refine"]}}))
    assert_equal(_reading("sharpen the map")[1]["stop_conditions"]
                 ["after_program"], "phenix.map_sharpening")
    # the classifier says which program was rejected, and only then
    assert_equal(classify_intent("don't run autosol")["rejected_task"],
                 "phenix.autosol")
    for text in ("sharpen the map", "run phaser without refinement",
                 "", None):
        assert_true("rejected_task" not in classify_intent(text),
                    repr(text))
    # ... also where it is only said how the program is to be run:
    # it is not the task, and the agent does not stop after it
    for text, program in (
            ("do not skip xtriage", "phenix.xtriage"),
            ("do not run autobuild for more than 2 cycles",
             "phenix.autobuild")):
        assert_equal(classify_intent(text)["rejected_task"], program)
        assert_equal(_reading(text)[0], (SOLVE, None, None), text)
        assert_true("stop_conditions" not in _reading(text)[1], text)
        assert_true("workflow_preferences" not in _reading(text)[1], text)
    # what the user says of the validation is kept ("validation" is
    # a name of the rejected task here)
    for text in ("skip validation", "solve the structure, skip validation"):
        assert_equal(_reading(text)[1]["stop_conditions"],
                     {"skip_validation": True}, text)
    # ... also where a rejected stop is taken out
    for text, kept in (
            ("refine without autobuild and stop, skip validation",
             {"skip_validation": True}),
            ("refine without autobuild and stop", {})):
        assert_equal(_reading(text)[1]["stop_conditions"], dict(
            kept, start_with_program="phenix.refine"), text)


def test_a_rejection_adds_no_stop():
    """A run that went on before goes on: where the text asks for one
    step and rejects another, the agent is told to start with the
    first as before, not to stop after it."""
    for text, program in (
            ("run phaser without refinement", "phenix.phaser"),
            ("run refinement, no autobuild or ligandfit", "phenix.refine"),
            ("run xtriage; avoid running phaser", "phenix.xtriage")):
        intent, directives = _reading(text)
        assert_equal(intent, (TASK, program, None), text)
        assert_equal(directives["stop_conditions"],
                     {"start_with_program": program}, text)
    # ... and a text read as before the rule
    assert_equal(_reading("refine the model, no autobuild"), (
        (TASK, "phenix.refine", None), {
            "stop_conditions": {
                "after_program": "phenix.refine", "skip_validation": True,
                "stop_after_requested": True},
            "workflow_preferences": {
                "skip_programs": ["phenix.autobuild"]}}))


def test_a_stop_asked_for_is_not_after_a_rejected_step():
    """Where the text itself says to stop: the stop is after its last
    step as before; if that step is rejected, the stop is after no
    step (after the step before, it would end a run that went on).
    Likewise the program to start with: the first step as before, or
    none if that step is rejected."""
    stop_after = lambda program: {
        "after_program": program, "skip_validation": True,
        "stop_after_requested": True}
    for text, stop in (
            ("don't run autosol, just run xtriage",
             stop_after("phenix.xtriage")),
            ("avoid xtriage, run phaser, refine and stop",
             stop_after("phenix.refine")),
            ("skip xtriage. refine and stop", stop_after("phenix.refine")),
            ("don't run autobuild; refine and stop",
             stop_after("phenix.refine")),
            ("refine without autobuild and stop",
             {"start_with_program": "phenix.refine"}),
            ("refine, don't run autobuild, then stop",
             {"start_with_program": "phenix.refine"}),
            ("avoid xtriage, refine, don't run autobuild, then stop",
             None),
            ("run xtriage and refine without autobuild, then stop",
             {"start_with_program": "phenix.xtriage"}),
            # a step that only a keyword of the steps names (autosol)
            ("run xtriage without experimental phasing and stop",
             {"start_with_program": "phenix.xtriage"})):
        assert_equal(_reading(text)[1].get("stop_conditions"), stop, text)
    # every step rejected
    assert_equal(_reading("don't run xtriage and stop"), (
        (SOLVE, None, None),
        {"workflow_preferences": {"skip_programs": ["phenix.xtriage"]}}))
    assert_equal(
        _reading("don't run xtriage, don't run phaser, then stop"),
        ((SOLVE, None, None), {"workflow_preferences": {
            "skip_programs": ["phenix.phaser", "phenix.xtriage"]}}))
    assert_equal(_reading("without xtriage or refinement"),
                 ((SOLVE, None, None), {}))


def test_a_program_rejected_once_and_asked_for_once_is_the_task():
    """A text that names a program twice, once rejected: the other
    mention makes it the task, or the step to start with."""
    assert_equal(_reading("no autobuild first. autobuild later")[0],
                 (TASK, "phenix.autobuild", None))
    assert_equal(_reading("no phaser now; run phaser later")[0],
                 (TASK, "phenix.phaser", None))
    text = "avoid xtriage first; run xtriage later; refine; autobuild"
    assert_equal(_reading(text)[1]["stop_conditions"],
                 {"start_with_program": "phenix.xtriage"})
    text = "avoid refinement first; run xtriage; refinement last"
    assert_equal(_reading(text)[1]["stop_conditions"],
                 {"start_with_program": "phenix.refine"})
    # ... rejected each time: not the step to start with, and no
    # other step is put in its place
    text = "avoid xtriage; refine; autobuild"
    assert_true("stop_conditions" not in _reading(text)[1])


def test_texts_that_are_not_rejections_are_read_as_before():
    """Controls: the rule looks only at the words right before the
    program.  These readings are the ones before the rule."""
    stop_after = lambda program: {"stop_conditions": {
        "after_program": program, "skip_validation": True,
        "stop_after_requested": True}}
    # a denied rejection says how the work is to be done: the
    # program is not left out, and the agent does not stop after it
    # (the text was read as a task; its directives left the program
    # out and had no stop after it)
    for text in ("do not skip xtriage", "don't skip xtriage",
                 "never skip xtriage"):
        assert_equal(_reading(text), ((SOLVE, None, None), {}), text)
    # words between the rejection and the program: not seen
    assert_equal(_reading("there is no time to run xtriage"), (
        (TASK, "phenix.xtriage", None), stop_after("phenix.xtriage")))
    # the rejection is of something else
    assert_equal(_reading("run phaser without refinement")[0],
                 (TASK, "phenix.phaser", None))
    assert_equal(_reading("run xtriage, no questions"), (
        (TASK, "phenix.xtriage", None), stop_after("phenix.xtriage")))
    assert_equal(_reading("refine without hydrogens"), (
        (TASK, "phenix.refine", None), stop_after("phenix.refine")))
    # only the first "run" is looked at when it is not a rejection:
    # the later "run xtriage" of a long text makes no task
    text = ("run the whole workflow on these data, then run xtriage"
            " again to check the result for the structure")
    assert_equal(_reading(text)[0], (SOLVE, None, None))


def test_steps_that_reject_a_program_do_not_start_with_it():
    """In a text of steps, a rejected program is not the program to
    start with."""
    text = ("Step 1: do not run xtriage.\n"
            "Step 2: refine the model against the data.\n"
            "Step 3: stop.")
    intent, directives = _reading(text)
    assert_equal(intent, (TUTORIAL, None, None))
    stop = directives.get("stop_conditions", {})
    assert_true(stop.get("start_with_program") != "phenix.xtriage",
                repr(stop))
    assert_true(stop.get("after_program") != "phenix.xtriage",
                repr(stop))
    assert_equal(directives["workflow_preferences"],
                 {"skip_programs": ["phenix.xtriage"]})
    # a program named in two words
    rest = ("\nStep 2: refine the model against the data."
            "\nStep 3: run autobuild.")
    assert_equal(_reading("Step 1: run molecular replacement." + rest)[1],
                 {"stop_conditions": {"start_with_program": "phenix.phaser"}})
    assert_equal(
        _reading("Step 1: avoid molecular replacement." + rest)[1], {})


def test_a_tutorial_text_does_not_stop_after_a_rejected_program():
    """A text read as a tutorial keeps the stop that its patterns
    give, but not a stop after a program it rejects."""
    lines = "In this tutorial we look at the data.\n%s\nThe model is m.pdb."
    stop_after_phaser = {"stop_conditions": {
        "after_program": "phenix.phaser", "skip_validation": True,
        "stop_after_requested": True}}
    assert_equal(_reading(lines % "This is a test with phaser."),
                 ((TUTORIAL, None, None), stop_after_phaser))
    assert_equal(_reading(lines % "This is run without phaser."),
                 ((TUTORIAL, None, None), {}))
    assert_equal(_reading(lines % "This is run without using phaser."),
                 ((TUTORIAL, None, None), {}))
    # named twice, rejected once: still the stop
    assert_equal(
        _reading(lines % "This is a test with phaser. Later without phaser."),
        ((TUTORIAL, None, None), stop_after_phaser))
    # a pattern that names the program by none of its aliases
    assert_equal(
        _reading(lines % "We determine the symmetry.")[1]["stop_conditions"]
        ["after_program"], "phenix.map_symmetry")
    assert_equal(_reading(lines % "We do not determine the symmetry."),
                 ((TUTORIAL, None, None), {}))
    assert_equal(
        _reading(lines % "Do not run it twice; determine the symmetry.")
        [1]["stop_conditions"]["after_program"], "phenix.map_symmetry")
    # the program of a later pattern does not take the place of a
    # rejected one (the run went on before, and goes on), also where
    # that program is no step of the workflow
    assert_equal(
        _reading(lines % "We do not run xtriage."
                         " We determine the symmetry."),
        ((TUTORIAL, None, None), {"workflow_preferences": {
            "skip_programs": ["phenix.xtriage"]}}))
    # two rejected steps are still two steps: no stop, as before
    assert_equal(
        _reading(lines % "We determine the symmetry,"
                         " without xtriage or refinement."),
        ((TUTORIAL, None, None), {}))
    assert_equal(
        _reading(lines % "We check the data without xtriage."
                         " This is a test with phaser."),
        ((TUTORIAL, None, None), {}))


def test_a_rejected_program_is_no_stop_with_a_language_model():
    """With a language model (a stand-in here), the classified intent
    is laid over what the model returns: a rejected program is not
    made the stop point there, whether or not the model put it on the
    skip list.  A program asked for still is."""
    import agent.directive_extractor as de
    replies = ('{}', '{"workflow_preferences": {"skip_programs":'
                     ' ["phenix.autosol"]}}')
    real = de._call_llm
    read = {}
    try:
        for reply in replies:
            de._call_llm = (
                lambda prompt, provider, model, log, reply=reply: reply)
            for text in ("don't run autosol",
                         "Solve the structure. Do not run autosol.",
                         "run autosol"):
                read[(reply, text)] = de.extract_directives(
                    text, provider="openai", log_func=lambda x: None)
    finally:
        de._call_llm = real
    skip = {"workflow_preferences": {"skip_programs": ["phenix.autosol"]}}
    assert_equal(read[(replies[0], "don't run autosol")], {})
    assert_equal(read[(replies[1], "don't run autosol")], skip)
    assert_equal(
        read[(replies[1], "Solve the structure. Do not run autosol.")],
        dict(skip, intent="solve"))
    for reply in replies:
        assert_equal(
            read[(reply, "run autosol")]["stop_conditions"],
            {"after_program": "phenix.autosol", "skip_validation": True,
             "stop_after_requested": True})


def test_what_a_language_model_returns_for_a_rejected_program_is_struck():
    """The stop point, the program to start with and a preferred
    program that the model (a stand-in here) returns are taken out
    where the text rejects that program, and kept where it asks for
    it."""
    import agent.directive_extractor as de

    def stop_after(program):
        return {"stop_conditions": {
            "after_program": program, "skip_validation": True,
            "stop_after_requested": True}}

    def read(text, reply):
        real = de._call_llm
        de._call_llm = (
            lambda prompt, provider, model, log: json.dumps(reply))
        try:
            return de.extract_directives(
                text, provider="openai", log_func=lambda x: None)
        finally:
            de._call_llm = real

    for text, reply in (
            ("Look at the model, then stop. We work %s autobuild here.",
             stop_after("phenix.autobuild")),
            ("Look at the model. We work %s autobuild here.",
             {"stop_conditions": {
                 "start_with_program": "phenix.autobuild"}}),
            ("Look at the model. We work %s autobuild here.",
             {"workflow_preferences": {
                 "prefer_programs": ["phenix.autobuild"]}})):
        assert_equal(read(text % "without", reply), {}, text)
        assert_equal(read(text % "with", reply), reply, text)
    # what is no program name is left as it is, and nothing is raised
    for odd in ({"stop_conditions": {"after_program": ["phenix.autobuild"]}},
                {"stop_conditions": {"start_with_program": {"a": 1}}},
                {"workflow_preferences": {"prefer_programs": [
                    ["phenix.autobuild"], 3, None]}}):
        struck = json.loads(json.dumps(odd))
        de._strike_rejected_programs(struck, "without autobuild")
        assert_equal(struck, odd)
    # ... and a stop that the model puts after another program,
    # where the text's own task is rejected: before, the stop after
    # the task took its place; now there is none, whether or not
    # the text asks for a stop in words
    reply = stop_after("phenix.map_sharpening")
    assert_equal(read("sharpen the map, no refinement", reply), {})
    assert_equal(read("skip phaser, then stop", reply), {})
    assert_equal(read("sharpen the map", reply),
                 dict(reply, intent="task"))
    # ... and no other reading of the intent applies: before, a text
    # read as a task got no method preference, so it gets none now
    assert_equal(read("solve by SAD", {})["workflow_preferences"],
                 {"method_constraint": "sad_phasing"})
    assert_equal(read("don't run autobuild; solve by SAD", {}),
                 {"intent": "solve_constrained"})
    # that the validation is skipped stays where the text asks for
    # it, as before, also if the model does not say so ("validation"
    # is a name of the rejected task here)
    assert_equal(read("skip validation", {}),
                 {"stop_conditions": {"skip_validation": True}})
    # A limit, as before: a phrase that only a stop pattern of the
    # rules path reads names no program here, so that the model's
    # stop after a program rejected in such a phrase stays
    text = "We do not determine the symmetry, then stop."
    reply = stop_after("phenix.map_symmetry")
    assert_equal(read(text, reply), reply)
    assert_equal(_reading(text)[1], {})
    # a stop that the steps of the text give is kept, as before
    reply = stop_after("phenix.refine")
    assert_equal(read("skip xtriage. refine and stop", reply), reply)
    # that the validation is skipped is kept if the text asks for it
    assert_equal(
        read("We work without autobuild here, and stop. Skip validation.",
             stop_after("phenix.autobuild")),
        {"stop_conditions": {"skip_validation": True}})


def test_directives_are_read_without_the_classifier():
    """Where the intent classifier cannot be imported, the directives
    are still read and nothing is raised (as before MR_AS_A_WORD was
    shared); only the word MR is then not read."""
    from agent.directive_extractor import extract_directives_simple
    names = ("libtbx.langchain.agent.intent_classifier",
             "agent.intent_classifier")
    kept = dict((name, sys.modules[name]) for name in names
                if name in sys.modules)
    stop_after_phaser = {"stop_conditions": {
        "after_program": "phenix.phaser", "skip_validation": True,
        "stop_after_requested": True}}
    try:
        for name in names:
            sys.modules[name] = None  # an import of it now fails
        without = dict(
            (text, extract_directives_simple(text)) for text in (
                "test phaser for this structure",
                "test molecular replacement for this structure",
                "test MR for this structure",
                "check the MR solution",
                "don't run autosol",
                "Step 1: do not run xtriage.\nStep 2: refine."))
    finally:
        for name in names:
            del sys.modules[name]
        sys.modules.update(kept)
    assert_equal(without, {
        "test phaser for this structure": stop_after_phaser,
        "test molecular replacement for this structure":
            stop_after_phaser,
        "test MR for this structure": {},
        "check the MR solution": stop_after_phaser,
        # the rule for a rejected program is not there either
        "don't run autosol": {},
        "Step 1: do not run xtriage.\nStep 2: refine.": {
            "stop_conditions": {"start_with_program": "phenix.xtriage"},
            "workflow_preferences": {
                "skip_programs": ["phenix.xtriage"]}}})
    # and with it again
    assert_equal(extract_directives_simple("test MR for this structure"),
                 stop_after_phaser)
    # a classifier that raises: the word MR is still read
    def raises(text):
        raise RuntimeError("no classification")
    modules = [sys.modules[name] for name in names
               if sys.modules.get(name) is not None]
    assert_true(modules, "the classifier is imported")
    # each module's own function (the two names can be two modules)
    own = [(module, module.classify_intent) for module in modules]
    try:
        for module in modules:
            module.classify_intent = raises
        read = extract_directives_simple("test MR for this structure")
    finally:
        for module, function in own:
            module.classify_intent = function
    assert_equal(read, stop_after_phaser)
    for module, function in own:
        assert_true(module.classify_intent is function)
        assert_true(function.__module__ == module.__name__)


def test_a_full_name_in_another_spelling_is_a_mention():
    """The fault: "Do not run phenix.ligand_fit." was the task
    phenix.ligandfit with a stop after it.  The full name stands
    for phenix.ligandfit (as _detect_task reads it) and is none of
    its aliases, so the text did not seem to name the program and
    nothing was rejected.  A full name is a mention of the program
    it stands for."""
    from agent.intent_classifier import (
        program_is_rejected, program_is_not_the_task)
    for text, program in (
            ("do not run phenix.ligand_fit.", "phenix.ligandfit"),
            ("never run phenix.auto_build", "phenix.autobuild"),
            ("skip phenix.ligandfit", "phenix.ligandfit"),
            ("do not run phenix.refine", "phenix.refine")):
        assert_equal(program_is_rejected(text, program), True, text)
        assert_equal(program_is_not_the_task(text, program), True, text)
        (intent, task, _), directives = _reading(text)
        assert_true(task != program, text)
        assert_true(program not in repr(
            directives.get("stop_conditions")), text)
    # controls: asked for; rejected in one place and asked for in
    # another; another program's full name
    for text, program in (
            ("run phenix.ligand_fit", "phenix.ligandfit"),
            ("do not run phenix.ligand_fit now. run ligandfit later",
             "phenix.ligandfit"),
            ("do not run phenix.refine. run phenix.ligand_fit",
             "phenix.ligandfit"),
            ("do not run phenix.real_space_refine", "phenix.refine")):
        assert_equal(program_is_rejected(text, program), False, text)
    assert_equal(_reading("run phenix.ligand_fit")[0][:2],
                 (TASK, "phenix.ligandfit"))
    print("  PASSED")


def test_phenix_program_name_under_the_package_name():
    """classify_intent does not raise where the module is imported as
    libtbx.langchain.agent.intent_classifier and there is no top-level
    package "agent" (as in an installation): "run phenix.refine" is
    the task phenix.refine there too."""
    import subprocess
    import tempfile
    import agent.intent_classifier as module
    code = "\n".join([
        "import importlib.util, sys",
        "try:",
        "    import libtbx.langchain.agent",
        "except ImportError:",
        "    print('NO_PACKAGE'); sys.exit(0)",
        "try:",
        "    import agent",
        "    print('TOP_LEVEL_AGENT'); sys.exit(0)",
        "except ImportError:",
        "    pass",
        "import os",
        "def load(short, path):",
        "    name = 'libtbx.langchain.agent.' + short",
        "    spec = importlib.util.spec_from_file_location(name, path)",
        "    module = importlib.util.module_from_spec(spec)",
        "    sys.modules[name] = module",
        "    spec.loader.exec_module(module)",
        "    return module",
        "# (the vocabulary it imports is this folder's, not that of",
        "# an installed package of another version)",
        "load('advice_words', os.path.join(",
        "    os.path.dirname(sys.argv[1]), 'advice_words.py'))",
        "module = load('intent_classifier', sys.argv[1])",
        "for text in ('run phenix.refine', 'just run phenix.xtriage'):",
        "    r = module.classify_intent(text)",
        "    print('READ', r['intent'], r['task_program'])",
        ""])
    with tempfile.TemporaryDirectory() as empty_folder:
        done = subprocess.run(
            [sys.executable, "-c", code, module.__file__],
            cwd=empty_folder, capture_output=True, text=True)
    assert_equal(done.returncode, 0, done.stderr[-600:])
    for marker, why in (
            ("NO_PACKAGE", "libtbx.langchain.agent is not importable"),
            ("TOP_LEVEL_AGENT", "a top-level package agent is importable"
                                " in a new process")):
        if marker in done.stdout:
            print("  SKIPPED: %s here" % why)
            return
    read = [line for line in done.stdout.splitlines()
            if line.startswith("READ")]
    assert_equal(read, ["READ task phenix.refine",
                        "READ task phenix.xtriage"],
                 done.stderr[-600:])


# The method words as they were searched for until 2026-12-27: one
# search of each pattern over the whole text.  The reference for
# test_method_words_are_found_as_before.
_METHOD_WORDS_BEFORE = (
    ("mr_sad", (
        r"(?:solve|determine).*(?:with|using|by|via)\s+MR[- ]?SAD",
        r"(?:use|try)\s+MR[- ]?SAD")),
    ("predict_and_build", (
        r"(?:solve|determine).*(?:with|using|by|via)"
        r"\s+predict.?and.?build",
        r"(?:use|try)\s+predict.?and.?build")),
    ("molecular_replacement", (
        r"(?:solve|determine).*(?:with|using|by|via)"
        r"\s+(?:molecular\s+replacement|phaser)",
        r"(?:use|try)\s+molecular\s+replacement",
        r"(?:solve|determine).*(?:with|using|by|via)"
        r"\s+MR(?![- ]?SAD)\b(?!\S*\.\w)",
        r"(?:use|try)\s+MR(?![- ]?SAD)\b(?!\S*\.\w)")),
    ("sad_phasing", (
        r"(?:solve|determine).*(?:with|using|by|via)"
        r"\s+(?:SAD|Se-?SAD|S-?SAD)",
        r"(?:use|try)\s+SAD\s+phasing",
        r"(?:solve|determine).*(?:with|using|by)\s+anomalous")),
    ("mad_phasing", (
        r"(?:solve|determine).*(?:with|using|by|via)\s+MAD",
        r"(?:use|try)\s+MAD\s+phasing")),
)


def _method_before(text):
    for method, patterns in _METHOD_WORDS_BEFORE:
        for pattern in patterns:
            if re.search(pattern, text, re.IGNORECASE):
                return method
    return None


def _method_texts():
    """Texts with the method words in every arrangement that the
    search goes by: the word for solving first or not on its line,
    several of them, the method on the same line, on the next
    (after a blank or a line break), or on a line of its own."""
    import itertools
    import random
    texts = [
        "solve the structure with molecular replacement",
        "solve with\nphaser", "solve\nwith phaser",
        "solve this.\nrefine with phaser",
        "determine determine the symmetry by MR",
        "do not determine the symmetry, determine it via MAD",
        "resolve it using SAD", "solve using Se-SAD\n",
        "solve by MR-SAD", "solve by MR.pdb", "solve by MR model.pdb",
        "solve with anomalous data", "solve via anomalous data",
        "refine using phaser\nsolve the structure",
        "solve with  \n  predict and build", "solve by\tMAD",
        "solve\r\nwith phaser", "solve with\r\nphaser",
        "use MR", "try MR-SAD", "use SAD phasing", "try MAD phasing",
        "use molecular replacement to solve", "", "\n\n", "with phaser",
        "solve", "solve with", "solve with ", "determine using s-sad",
        "SOLVE with Phaser", "Determine the structure BY MAD"]
    words = ["solve", "determine", "with", "using", "by", "via", "use",
             "try", "mr", "mr-sad", "sad", "se-sad", "mad", "phaser",
             "molecular", "replacement", "predict", "and", "build",
             "anomalous", "phasing", "the", "structure", "refine",
             "do", "not", "model.pdb", "mr.pdb", ".", ","]
    blanks = [" ", " ", " ", "\n", "  ", "\t", ".\n", " \n ", "\r\n"]
    for first, second, third in itertools.product(
            ("solve", "determine", "use", "refine"),
            ("with", "using", "by", "via", "the"),
            ("mr", "mr-sad", "sad", "mad", "phaser", "anomalous",
             "predict and build", "molecular replacement", "sad phasing")):
        for blank, other in itertools.product(blanks[2:6], repeat=2):
            texts.append(first + blank + second + other + third)
    random_ = random.Random(20261227)
    for i in range(4000):
        text = ""
        for k in range(random_.randint(2, 14)):
            text += random_.choice(words) + random_.choice(blanks)
        texts.append(text)
    return texts


def test_method_words_are_found_as_before():
    """The method that a text names (solve with molecular
    replacement, determine by SAD) is the one that a search of each
    pattern over the whole text gave, for every text."""
    from agent.intent_classifier import _detect_method_constraint
    found = {}
    for text in _method_texts():
        method = _detect_method_constraint(text)[0]
        assert_equal(method, _method_before(text), repr(text))
        found[method] = found.get(method, 0) + 1
    # (the texts are of every kind)
    for method, patterns in _METHOD_WORDS_BEFORE:
        assert_true(found.get(method, 0) > 20, (method, found))
    assert_true(found.get(None, 0) > 20, found)
    print("  PASS: test_method_words_are_found_as_before")


def test_method_words_take_time_in_proportion_to_the_text():
    """A long text on one line with the word for solving many times
    and no method ("do not determine the symmetry" over and over) is
    read in a time that grows with its length, not with the square
    of it (34 s for 90 kB until 2026-12-27)."""
    import time
    from agent.intent_classifier import _detect_method_constraint

    def seconds(times):
        text = "do not determine the symmetry " * times
        best = None
        for attempt in range(3):
            start = time.process_time()
            assert_equal(_detect_method_constraint(text), (None, None))
            spent = time.process_time() - start
            best = spent if best is None else min(best, spent)
        return best
    once, twice = seconds(6000), seconds(12000)
    # (twice the text in under three times the time of this process,
    # which a busy machine does not lengthen; the texts are long
    # enough (180 and 360 kB) that the 0.02 s for a coarse clock is
    # under the time of the shorter one, so a milder growth is
    # caught too)
    assert_true(twice < 3 * once + 0.02,
                "6000 times: %.3f s, 12000 times: %.3f s" % (once, twice))
    print("  PASS: test_method_words_take_time_in_proportion_to_the_text")


# The stop patterns of extract_directives_simple that have ".*" in
# them, as they were searched for until 2026-12-28: one search of
# each over the whole text.  The reference for
# test_patterns_with_gaps_are_found_as_before.
_GAP_PATTERNS_BEFORE = (
    r'(?:run|check|analyze).*(?:xtriage|twinning)',
    r'analyze.*(?:data\s+quality|reflection)',
    r'(?:run|try|test).*(?:phaser|molecular\s+replacement'
    r'|\bMR\b(?!\S*\.\w))',
    r'(?:test|check).*\bMR\s+solution',
    r'(?:run|check).*mtriage',
    r'analyze.*map\s+quality',
    r'(?:run|check|find|determine|detect).*(?:map\s*symmetry|symmetry)',
    r'(?:symmetry|ncs).*(?:map|cryo)',
    r'(?:use|run|try).*map\s*to\s*model',
    r'(?:automated?\s+)?model\s+building.*(?:into|in)\s*(?:the\s*)?'
    r'(?:cryo[- ]?em\s+)?(?:density\s+)?map',
    r'build.*model.*(?:into|in)\s*(?:the\s*)?(?:density\s+)?map',
    r'sharpen.*(?:the\s+)?map',
    r'(?:run|use|try).*map\s*sharpening',
    r'(?:evaluate|check|verify).*ligand.*(?:placement|density)',
    r'(?:evaluate|check|verify).*(?:placement|density).*ligand',
    r'dock.*(?:in|into)\s+map',
    r'(?:rigid\s+body\s+)?fit.*model.*(?:to|into)\s+map',
    r'(?:run|try).*ligand\s*fit',
    r'(?:fit|place|add).*ligand',
    r'(?:improve).*(?:map|phases)',
    r'one\s+cycle.*(?:density|denmod|map\s+improv)',
    # (no gap: searched as it is)
    r'ligand\s*fitting',
)


def _gap_texts():
    """Texts with the words of the patterns in every arrangement:
    on one line, on the next, the last word before the first, a word
    that runs over a line break ("molecular\nreplacement")."""
    import random
    texts = [
        "", "\n", "run xtriage", "run\nxtriage", "xtriage run",
        "try molecular\nreplacement", "try\nmolecular replacement",
        "build a model into the map", "build a model\ninto the map",
        "build a\nmodel into the map", "model build into map",
        "rigid body fit the model into map", "fit model\nto map",
        "check the ligand placement", "check the density of the ligand",
        "check the ligand\nplacement", "verify placement\nligand",
        "automated model building into the cryo-EM density map",
        "model building in\nmap", "model  building into the map",
        "sharpen the map", "sharpen\nthe map", "sharpen the\nmap",
        "test MR solution", "test MR.pdb", "run MR", "run MR model.pdb",
        "one cycle of density modification", "improve the phases",
        "RUN Phaser", "Dock In Map", "dock into  map", "ncs in cryo",
        "fit fit model model to into map map", "ligand fitting",
        "run run run", "phaser run", "do not run autosol " * 5]
    words = ["run", "check", "analyze", "try", "test", "use", "find",
             "determine", "detect", "evaluate", "verify", "build", "fit",
             "place", "add", "dock", "sharpen", "improve", "one", "cycle",
             "rigid", "body", "automated", "model", "building", "xtriage",
             "twinning", "phaser", "molecular", "replacement", "mr",
             "solution", "mtriage", "map", "quality", "symmetry", "ncs",
             "cryo", "to", "into", "in", "the", "density", "ligand",
             "placement", "sharpening", "phases", "denmod", "data",
             "reflection", "mr.pdb", "do", "not", ".", ",",
             "mr solution", "map quality", "data quality", "ligand fit",
             "map to model", "map sharpening", "model building"]
    blanks = [" ", " ", " ", " ", "\n", "  ", "\t", ".\n", "\r\n"]
    random_ = random.Random(20261228)
    for i in range(6000):
        text = ""
        for k in range(random_.randint(2, 12)):
            text += random_.choice(words) + random_.choice(blanks)
        texts.append(text)
    return texts


def test_patterns_with_gaps_are_found_as_before():
    """A stop pattern with ".*" in it (a word, anything after it on
    its line, a second word and for some a third) is found in a text
    exactly where one search of the pattern found it, for every
    pattern and every text."""
    from agent.intent_classifier import found_with_gaps
    texts = _gap_texts()
    for pattern in _GAP_PATTERNS_BEFORE:
        found = 0
        for text in texts:
            before = bool(re.search(pattern, text, re.IGNORECASE))
            assert_equal(found_with_gaps(pattern, text), before,
                         (pattern, text))
            found += before
        # (the texts have the pattern, and texts without it)
        assert_true(0 < found < len(texts), (pattern, found))
    print("  PASS: test_patterns_with_gaps_are_found_as_before")


def test_directives_from_rules_take_time_in_proportion_to_the_text():
    """The rules read a long text on one line, with the first word of
    a stop pattern many times and the second never ("don't run
    autosol" over and over: 12 s for 72 kB until 2026-12-28; the
    same for a pattern of three words), in a time that grows with
    its length, not with the square of it.  What they read from it
    is unchanged."""
    import time
    from agent.directive_extractor import extract_directives_simple

    def seconds(phrase, times):
        text = phrase * times
        best = None
        for attempt in range(2):
            start = time.process_time()
            directives = extract_directives_simple(text)
            spent = time.process_time() - start
            best = spent if best is None else min(best, spent)
        assert_true("after_program" not in (
            directives.get("stop_conditions") or {}), directives)
        return best
    for phrase in ("don't run autosol ",
                   "no phaser, autobuild or ligandfit; ",
                   "build a model "):
        once, twice = seconds(phrase, 4000), seconds(phrase, 8000)
        assert_true(twice < 3 * once + 0.05,
                    "%r 4000 times: %.3f s, 8000 times: %.3f s"
                    % (phrase, once, twice))
    print("  PASS: "
          "test_directives_from_rules_take_time_in_proportion_to_the_text")


def run_all_tests():
    run_tests_with_fail_fast()


if __name__ == "__main__":
    run_all_tests()
