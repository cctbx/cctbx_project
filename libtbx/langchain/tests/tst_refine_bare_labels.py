"""
No bare "labels=..." is added to phenix.refine from advice or a strategy.

In a live run the user named the data labels.  The advice summary
carried the line "labels=IOBS,SIGIOBS"; inject_user_params read the
value up to the comma and appended a bare "labels=IOBS" to the
phenix.refine command, which phenix.refine stops on ("Sorry: Ambiguous
parameter definition: labels = IOBS").  A strategy key "labels" was
passed to phenix.refine in the same bare form.
"""

import copy
import os
import shutil
import sys
import tempfile

_HERE = os.path.dirname(os.path.abspath(__file__))
_PARENT = os.path.dirname(_HERE)
if _PARENT not in sys.path:
    sys.path.insert(0, _PARENT)

from agent import command_postprocessor as cp
from agent.program_registry import ProgramRegistry

# The lines of the advice summary of the live run that carry the labels
ADVICE = """4. **Key Parameters**:
   - Data labels: IOBS,SIGIOBS (intensities)

5. **Program Parameters**:
   labels=IOBS,SIGIOBS

6. **Special Instructions**:
   - Use the IOBS,SIGIOBS intensity columns from the reflection file.
"""
REFINE = "phenix.refine model.pdb data.mtz"


def _label_words(command):
    return [w for w in command.split() if "labels" in w]


def test_advice_labels_are_not_added_bare_to_refine():
    """The live run's advice adds no labels argument to refine."""
    assert cp.inject_user_params(REFINE, ADVICE, "phenix.refine") == REFINE
    # through the entry point the agent calls
    command = cp.postprocess_command(
        REFINE, "phenix.refine", user_advice=ADVICE)
    assert _label_words(command) == [], command
    for advice in ("labels=IOBS", 'labels="IOBS,SIGIOBS"', "LABELS=IOBS",
                   "labels=None", "labels=data.mtz"):
        assert cp.inject_user_params(
            REFINE, advice, "phenix.refine") == REFINE, advice
    # the other settings of the same text are added as before
    assert cp.inject_user_params(
        REFINE, "nproc=4 labels=IOBS,SIGIOBS ordered_solvent=True",
        "phenix.refine") == REFINE + " nproc=4 ordered_solvent=True"


def test_bare_labels_are_removed_from_a_refine_command():
    """Dotted paths and the file names tried here are kept, as on master.

    (A file argument with a directory, the word and an extension the
    clean-up does not know, work/labels=options.phil, is cut at the word.)
    """
    for bare in ("labels=IOBS", "labels=IOBS,SIGIOBS", 'labels="IOBS"',
                 "LABELS=IOBS"):
        assert cp.sanitize_command(
            REFINE + " " + bare + " nproc=2", "phenix.refine") == \
            REFINE + " nproc=2", bare
    for kept in ('xray_data.labels="IOBS,SIGIOBS"',
                 "miller_array.labels.name=IOBS,SIGIOBS",
                 "refinement.input.xray_data.labels=IOBS"):
        command = REFINE + " " + kept + " nproc=2"
        assert cp.sanitize_command(command, "phenix.refine") == command, kept
    # a file whose name has the word, and a value that is a file name
    for command in ("phenix.refine /data/labels=model.pdb data.mtz",
                    'phenix.refine "my labels=model.pdb" data.mtz',
                    REFINE + " labels=data.mtz"):
        assert cp.sanitize_command(command, "phenix.refine") == command
    allow, flags = cp._load_prog_allowlist("phenix.refine")
    assert "labels" not in allow
    assert "nproc" in allow and "high_resolution" in allow


def _build(program, strategy):
    folder = tempfile.mkdtemp()
    try:
        files = {"model": os.path.join(folder, "PHASER.1.pdb"),
                 "data_mtz": os.path.join(folder, "data.mtz")}
        for path in files.values():
            with open(path, "w", encoding="utf-8") as f:
                f.write("x\n")
        logs = []
        command = ProgramRegistry().build_command(
            program, files, strategy=strategy, log=logs.append)
        return command, logs
    finally:
        shutil.rmtree(folder, ignore_errors=True)


def test_strategy_labels_are_not_passed_bare_to_refine():
    """A strategy key "labels" is left out for refine, with a log line."""
    for value in ("IOBS,SIGIOBS", "IOBS", ["IOBS", "SIGIOBS"], None):
        for key in ("labels", "LABELS"):
            strategy = {key: value, "nproc": 2}
            command, logs = _build("phenix.refine", strategy)
            assert _label_words(command) == [], (key, value, command)
            noted = [line for line in logs
                     if line.startswith("AMBIGUOUS:")]
            # one line, naming the key as given and the program
            assert len(noted) == 1, (key, logs)
            assert "'%s'" % key in noted[0], noted
            assert "phenix.refine" in noted[0], noted
            assert "refinement.main.nproc=2" in command.split(), command
            # the caller's dictionary is not changed
            assert strategy == {key: value, "nproc": 2}
    command, logs = _build("phenix.refine", {"labels": "IOBS,SIGIOBS"})
    assert [line for line in logs if line.startswith("AMBIGUOUS:")], logs
    # refine's own flag and a dotted path are written as before
    command, logs = _build("phenix.refine", {"obs_labels": "IOBS,SIGIOBS"})
    assert _label_words(command) == ['xray_data.labels="IOBS,SIGIOBS"']
    assert not [line for line in logs if line.startswith("AMBIGUOUS:")]
    command, logs = _build(
        "phenix.refine", {"miller_array.labels.name": "IOBS"})
    assert _label_words(command) == ["miller_array.labels.name=IOBS"]
    # the other short names are passed on as before
    command, logs = _build("phenix.refine", {"job_title": "test"})
    assert "job_title=test" in command.split(), command


def test_the_registry_reads_the_entry_as_the_postprocessor_does():
    """A tuple, and a word in capitals, in the entry count as well."""
    registry = ProgramRegistry()
    entry = copy.deepcopy(registry.get_program("phenix.refine"))
    entry["ambiguous_bare_parameters"] = ("Labels",)
    registry.get_program = lambda name: entry
    folder = tempfile.mkdtemp()
    try:
        files = {"model": os.path.join(folder, "PHASER.1.pdb"),
                 "data_mtz": os.path.join(folder, "data.mtz")}
        for path in files.values():
            with open(path, "w", encoding="utf-8") as f:
                f.write("x\n")
        logs = []
        command = registry.build_command(
            "phenix.refine", files, strategy={"labels": "IOBS"},
            log=logs.append)
    finally:
        shutil.rmtree(folder, ignore_errors=True)
    assert _label_words(command) == [], command
    assert [line for line in logs if line.startswith("AMBIGUOUS:")], logs


def test_other_programs_as_before():
    """The commands master gives; only phenix.refine has the field."""
    def inject(program, advice):
        return cp.inject_user_params(
            program + " m.pdb d.mtz", advice, program)
    assert inject("phenix.map_symmetry", "resolution=3 resolution=2") == \
        "phenix.map_symmetry m.pdb d.mtz resolution=3 resolution=2"
    assert inject("phenix.autosol",
                  "atom_type=Se sites=4 labels=IOBS,SIGIOBS") == \
        "phenix.autosol m.pdb d.mtz atom_type=Se sites=4"
    for program in ("phenix.phaser", "phenix.autobuild", "phenix.xtriage",
                    "phenix.real_space_refine", "phenix.molprobity"):
        assert inject(program, ADVICE) == program + " m.pdb d.mtz", program
    for program, strategy, expected in (
            ("phenix.phaser", {"labels": "IOBS,SIGIOBS"}, []),
            ("phenix.phaser", {"obs_labels": "IOBS,SIGIOBS"},
             ["phaser.xray_data.obs_labels=IOBS,SIGIOBS"]),
            ("phenix.xtriage", {"labels": "IOBS,SIGIOBS"},
             ["labels=IOBS,SIGIOBS"]),
            ("phenix.autosol", {"labels": "IOBS,SIGIOBS"},
             ["labels=IOBS,SIGIOBS"]),
            ("phenix.autobuild", {"labels": "IOBS,SIGIOBS"},
             ["labels=IOBS,SIGIOBS"]),
            ("phenix.real_space_refine", {"labels": "IOBS,SIGIOBS"},
             ["labels=IOBS,SIGIOBS"])):
        command, logs = _build(program, strategy)
        assert _label_words(command) == expected, (program, command)
    import yaml
    path = os.path.join(_PARENT, "knowledge", "programs.yaml")
    with open(path, encoding="utf-8") as f:
        programs = yaml.safe_load(f)
    having = dict(
        (name, entry["ambiguous_bare_parameters"])
        for name, entry in programs.items()
        if isinstance(entry, dict) and "ambiguous_bare_parameters" in entry)
    assert having == {"phenix.refine": ["labels"]}, having
    # the YAML checker knows the field
    from agent import yaml_tools
    issues = yaml_tools.validate_yaml_structure(programs, path)
    assert not [message for level, message in issues
                if "ambiguous_bare_parameters" in message], issues


def test_ambiguous_bare_parameters_reads_the_entry():
    """A list or tuple of words, lower case; a string or no entry: none."""
    f = cp.ambiguous_bare_parameters
    # not a set the caller could change
    for entry in ({"ambiguous_bare_parameters": ["labels"]},
                  {"ambiguous_bare_parameters": "labels"}, {}, None):
        assert isinstance(f(entry), frozenset), entry
    assert f({"ambiguous_bare_parameters": ["Labels", "x", 3]}) == \
        frozenset(["labels", "x"])
    assert f({"ambiguous_bare_parameters": ("Labels",)}) == \
        frozenset(["labels"])
    assert f({"ambiguous_bare_parameters": "labels"}) == frozenset()
    assert f({}) == frozenset()
    assert f(None) == frozenset()
    from knowledge.yaml_loader import get_program
    assert f(get_program("phenix.refine")) == frozenset(["labels"])
    assert f(get_program("phenix.phaser")) == frozenset()


def run_all_tests():
    test_advice_labels_are_not_added_bare_to_refine()
    test_bare_labels_are_removed_from_a_refine_command()
    test_strategy_labels_are_not_passed_bare_to_refine()
    test_the_registry_reads_the_entry_as_the_postprocessor_does()
    test_other_programs_as_before()
    test_ambiguous_bare_parameters_reads_the_entry()


if __name__ == "__main__":
    run_all_tests()
    print("OK")
