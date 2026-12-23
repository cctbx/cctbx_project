"""
Tests for Intent Classifier (v115).

Tests the four intent categories: solve, solve_constrained,
task, tutorial.

Run with: python3 tests/tst_intent_classifier.py
"""

from __future__ import absolute_import, division, print_function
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
                "check the MR solution"))
    finally:
        for name in names:
            del sys.modules[name]
        sys.modules.update(kept)
    assert_equal(without, {
        "test phaser for this structure": stop_after_phaser,
        "test molecular replacement for this structure":
            stop_after_phaser,
        "test MR for this structure": {},
        "check the MR solution": stop_after_phaser})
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
