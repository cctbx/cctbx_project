"""
Tests for Intent Classifier (v115).

Tests the four intent categories: solve, solve_constrained,
task, tutorial.

Run with: python3 tests/tst_intent_classifier.py
"""

from __future__ import absolute_import, division, print_function
import json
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
    ("don't just run phaser", "phenix.phaser"),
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


def test_the_rule_for_a_rejection():
    """rejected_at: the words right before a name reject it, alone
    or in a list joined by "or"; a denied rejection does not."""
    from agent.intent_classifier import rejected_at
    cases = (
        ("skip xtriage", "xtriage", True),
        ("without the refinement", "refinement", True),
        ("avoid using phaser", "phaser", True),
        ("do not compute a polder map", "polder", True),
        ("do not just run phaser", "phaser", True),
        ("don\u2019t run autosol", "autosol", True),
        ("do not run mr or autobuilding", "mr", True),
        ("do not run mr or autobuilding", "autobuild", True),
        ("no phaser, autobuild or ligandfit", "autobuild", True),
        ("no phaser, autobuild or ligandfit", "ligandfit", True),
        # denied
        ("do not skip xtriage", "xtriage", False),
        ("never skip phaser or xtriage", "xtriage", False),
        # other words in between, or no rejecting word
        ("no need to run xtriage", "xtriage", False),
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
            (start + ", resolve or ligandfit", True),
            (start + " " + "x" * 170 + " or ligandfit", True),
            (start + " " + "x" * 190 + " or ligandfit", False),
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
        "don't just run phaser", "phenix.phaser", (r"run.*phaser",)), True)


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
    # the four of the design note, whole: the rejected program is on
    # the skip list where the skip list reads it
    # (tst_directive_extractor.py), and nothing else is set
    def skip(program):
        return {"workflow_preferences": {"skip_programs": [program]}}
    assert_equal(_reading("don't run autosol"),
                 ((SOLVE, None, None), skip("phenix.autosol")))
    assert_equal(_reading("skip molecular replacement"),
                 ((SOLVE, None, None), {}))
    assert_equal(_reading("without xtriage"),
                 ((SOLVE, None, None), skip("phenix.xtriage")))
    assert_equal(_reading("don't run phenix.autosol"),
                 ((SOLVE, None, None), skip("phenix.autosol")))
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
    # the skip list (tst_directive_extractor.py)
    assert_equal(_reading("skip xtriage"), ((SOLVE, None, None), {
        "workflow_preferences": {"skip_programs": ["phenix.xtriage"]}}))
    assert_equal(_reading("do not use phaser"), ((SOLVE, None, None), {
        "workflow_preferences": {"skip_programs": ["phenix.phaser"]}}))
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
                 "do not skip xtriage", "", None):
        assert_true("rejected_task" not in classify_intent(text),
                    repr(text))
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
                 ((SOLVE, None, None), {"workflow_preferences": {
                     "skip_programs": ["phenix.xtriage"]}}))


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
    # a denied rejection asks for the program
    for text in ("do not skip xtriage", "don't skip xtriage",
                 "never skip xtriage"):
        assert_equal(_reading(text)[0], (TASK, "phenix.xtriage", None),
                     text)
    # words between the rejection and the program: not seen
    assert_equal(_reading("there is no need to run xtriage"), (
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
        "name = 'libtbx.langchain.agent.intent_classifier'",
        "spec = importlib.util.spec_from_file_location(name, sys.argv[1])",
        "module = importlib.util.module_from_spec(spec)",
        "sys.modules[name] = module",
        "spec.loader.exec_module(module)",
        "for text in ('run phenix.refine', 'just run phenix.xtriage'):",
        "    r = module.classify_intent(text)",
        "    print('READ', r['intent'], r['task_program'])",
        ""])
    with tempfile.TemporaryDirectory() as empty_folder:
        done = subprocess.run(
            [sys.executable, "-c", code, module.__file__],
            cwd=empty_folder, capture_output=True, text=True)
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


def run_all_tests():
    run_tests_with_fail_fast()


if __name__ == "__main__":
    run_all_tests()
