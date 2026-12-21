"""
Small faults in the commands the agent writes.

1. sanitize_command cut a file argument whose path has "word=" in it
   (work/foo=options.phil became work/).  A setting's name now has to
   start an argument.
2. A bare "labels=..." was added to phenix.refine from the advice text
   or a strategy; phenix.refine stops on it ("Sorry: Ambiguous
   parameter definition: labels = IOBS").

Run with: libtbx.python tests/tst_command_small_fixes.py
"""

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


# ---- 1. file arguments with "word=" in the path -----------------------

def test_a_file_path_with_an_equals_sign_is_kept():
    """The path is kept whole; a setting beside it is still examined."""
    for name in ("work/foo=options.phil", "work/foo=model.pdb.gz",
                 "/data/a=b/c=d.eff.gz", "../foo=1", "work/unit_cell=None",
                 "work/space_group=determination", "work/my-file=x.phil",
                 "C:\\data\\foo=options.phil",
                 '"my dir/foo=options.phil"', "'work/foo=options.phil'",
                 '"work/a=b =options.phil"'):
        for program in ("phenix.refine", "phenix.autobuild",
                        "phenix.map_symmetry"):
            command = "%s model.pdb %s data.mtz" % (program, name)
            logs = []
            cleaned = cp.sanitize_command(
                command + " foo=1", program, log=logs.append)
            assert cleaned == command, (command, cleaned)
            # one log line, for foo=1
            assert len(logs) == 1 and "'foo=1'" in logs[0], logs
    # also when the word is on the list of settings not to be used
    cleaned = cp.sanitize_command(
        "phenix.refine model.pdb work/ncs=a.phil data.mtz ncs=True",
        "phenix.refine", bad_inject_params=set(["ncs"]))
    assert cleaned == "phenix.refine model.pdb work/ncs=a.phil data.mtz", \
        cleaned
    # the "Not <word>" pass leaves such a path alone too
    command = 'phenix.refine "my dir/unit_cell=Not available" data.mtz'
    assert cp.sanitize_command(command, "phenix.refine") == command, \
        cp.sanitize_command(command, "phenix.refine")
    # a path that ends in "=" does not take the next argument with it
    for bad in ("space_group=determination", "space_group=None", "foo=1"):
        command = "phenix.refine model.pdb work/a= %s data.mtz" % bad
        cleaned = cp.sanitize_command(command, "phenix.refine")
        assert cleaned == "phenix.refine model.pdb work/a= data.mtz", \
            (command, cleaned)
    # a "word=" glued to other text without a quote is part of that
    # argument and is kept (master cut it off: "d.mtz,")
    for command in ("phenix.refine m.pdb d.mtz,foo=1",
                    "phenix.refine m.pdb d.mtz:foo=1 nproc=2"):
        cleaned = cp.sanitize_command(command, "phenix.refine")
        assert cleaned == command, (command, cleaned)


def test_settings_that_start_an_argument_are_cleaned():
    """After white space, after a closing quote, and with dashes."""
    for command, expected in (
            ("phenix.refine m.pdb d.mtz foo=1 nproc=2",
             "phenix.refine m.pdb d.mtz nproc=2"),
            ("phenix.refine m.pdb d.mtz\tfoo=1\nnproc=2",
             "phenix.refine m.pdb d.mtz\nnproc=2"),
            ("foo=1 phenix.refine m.pdb", "phenix.refine m.pdb"),
            ("phenix.refine m.pdb d.mtz space_group = None nproc=2",
             "phenix.refine m.pdb d.mtz nproc=2"),
            ('phenix.refine m.pdb d.mtz foo="a b" nproc=2',
             "phenix.refine m.pdb d.mtz nproc=2"),
            ('phenix.refine "dir/model.pdb"space_group=None d.mtz',
             'phenix.refine "dir/model.pdb" d.mtz'),
            ("phenix.refine 'dir/model.pdb'space_group=None d.mtz",
             "phenix.refine 'dir/model.pdb' d.mtz"),
            ('phenix.refine m.pdb d.mtz '
             'crystal_symmetry.space_group="None"foo=1',
             "phenix.refine m.pdb d.mtz"),
            # a setting whose value holds a path with "=" is one argument
            ('phenix.refine m.pdb d.mtz job_title="see work/a=b" foo=1',
             'phenix.refine m.pdb d.mtz job_title="see work/a=b"'),
            ("phenix.refine m.pdb d.mtz foo=work/options.phil",
             "phenix.refine m.pdb d.mtz foo=work/options.phil"),
            ("phenix.refine m.pdb d.mtz xray_data.high_resolution=2.5",
             "phenix.refine m.pdb d.mtz xray_data.high_resolution=2.5")):
        cleaned = cp.sanitize_command(command, "phenix.refine")
        assert cleaned == expected, (command, cleaned)
    # with dashes the setting is found (the dashes are not part of it
    # and stay, as on master)
    for command, expected in (
            ("phenix.refine m.pdb d.mtz --foo=bar nproc=2",
             "phenix.refine m.pdb d.mtz -- nproc=2"),
            ("phenix.refine m.pdb d.mtz -foo=bar nproc=2",
             "phenix.refine m.pdb d.mtz - nproc=2"),
            ("phenix.refine m.pdb d.mtz --space_group=determination",
             "phenix.refine m.pdb d.mtz --")):
        cleaned = cp.sanitize_command(command, "phenix.refine")
        assert cleaned == expected, (command, cleaned)


# ---- 2. a bare labels= for phenix.refine ------------------------------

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
    # the log gives the reason for the word, and the earlier reason
    # for a word that is just not one of refine's settings
    logs = []
    cp.inject_user_params(
        REFINE, "labels=IOBS foo_bar=3", "phenix.refine", log=logs.append)
    skipped = [line for line in logs if "skipped" in line]
    assert len(skipped) == 1, logs
    assert "labels (bare, ambiguous without a scope)" in skipped[0], skipped
    assert "foo_bar (bare, not in strategy_flags)" in skipped[0], skipped
    # a dotted name in the advice is added, also when the command came
    # with a bare labels=, which is removed
    command = cp.postprocess_command(
        REFINE + " labels=IOBS", "phenix.refine",
        user_advice="refinement.input.xray_data.labels=IOBS")
    assert _label_words(command) == \
        ["refinement.input.xray_data.labels=IOBS"], command
    # the other settings of the same text are added as before
    assert cp.inject_user_params(
        REFINE, "nproc=4 labels=IOBS,SIGIOBS ordered_solvent=True",
        "phenix.refine") == REFINE + " nproc=4 ordered_solvent=True"


def test_bare_labels_are_removed_from_a_refine_command():
    """Dotted names, and file names that hold the word, are kept."""
    # refine stops on the bare word, also when the value is a file
    # name followed by labels (the form refine prints in its own error)
    for bare in ("labels=IOBS", "labels=IOBS,SIGIOBS", 'labels="IOBS"',
                 "LABELS=IOBS", "labels=/work/data.mtz:IOBS",
                 "labels=/work/data.mtz:IOBS,SIGIOBS",
                 'labels="/work/data.mtz:IOBS"', "labels=data.mtz:IOBS",
                 "labels=C:/work/data.mtz:IOBS",
                 "Labels=/work/data.mtz:IOBS"):
        logs = []
        assert cp.sanitize_command(
            REFINE + " " + bare + " nproc=2", "phenix.refine",
            log=logs.append) == REFINE + " nproc=2", bare
        # one log line, with the reason
        assert len(logs) == 1 and "ambiguous without a scope" in logs[0] \
            and "not in strategy_flags" not in logs[0], (bare, logs)
    # a whole argument, also after a quoted value with an apostrophe
    assert cp.sanitize_command(
        REFINE + ' refinement.output.job_title="input\'s title" '
        'labels=/work/data.mtz:IOBS', "phenix.refine") == \
        REFINE + ' refinement.output.job_title="input\'s title"'
    spans = cp._argument_spans
    assert spans('a "b c" d\\ e \'f g\'') == \
        set([(0, 1), (2, 7), (8, 12), (13, 18)])
    assert spans('a "b') == set() and spans("a 'b") == set()
    assert spans('a b\\') == set() and spans("") == set()
    # another bare word that is not a setting: the earlier reason, and
    # its file-like value is kept as before
    logs = []
    assert cp.sanitize_command(
        REFINE + " foo=1 foo=/work/a.mtz", "phenix.refine",
        log=logs.append) == REFINE + " foo=/work/a.mtz"
    assert len(logs) == 1 and "not in strategy_flags" in logs[0], logs
    # a program without the field keeps a file-like value as before
    command = "phenix.autobuild m.pdb d.mtz labels=/work/data.mtz:IOBS"
    assert cp.sanitize_command(command, "phenix.autobuild") == command
    for kept in ('xray_data.labels="IOBS,SIGIOBS"',
                 "miller_array.labels.name=IOBS,SIGIOBS",
                 "refinement.input.xray_data.labels=IOBS"):
        command = REFINE + " " + kept + " nproc=2"
        assert cp.sanitize_command(command, "phenix.refine") == command, kept
    # a file whose name has the word, and an argument that can be the
    # name of a file: as before this change
    for command in ("phenix.refine /data/labels=model.pdb data.mtz",
                    "phenix.refine work/labels=options.phil data.mtz",
                    REFINE + " labels=data.mtz",
                    "phenix.refine labels=model.pdb data.mtz",
                    REFINE + " labels=/work/data.mtz",
                    "phenix.refine labels=work/model data.mtz",
                    "phenix.refine labels=work/model.pdb~ data.mtz",
                    "phenix.refine labels=C:/data/model.pdb data.mtz",
                    "phenix.refine labels=C:\\data\\x.mtz model.pdb",
                    REFINE + " labels=I/SIGI",
                    'phenix.refine "labels=work/my model.pdb" data.mtz',
                    # as part of another argument the form is left
                    # as it is
                    REFINE + ' "labels=/work/data.mtz:IOBS"',
                    REFINE + ' "refinement.output.job_title=Use '
                    'labels=a/b.mtz:IOBS"',
                    REFINE + " job_title='Use labels=a/b.mtz:IOBS'",
                    REFINE + " refinement.output.job_title=Use\\ "
                    "labels=a/b.mtz:IOBS",
                    REFINE + ' refinement.output.job_title="a \\" '
                    'labels=a/b.mtz:IOBS"',
                    # a no-break space does not end an argument
                    REFINE + " refinement.output.job_title=Use\u00a0"
                    "labels=a/b.mtz:IOBS",
                    'phenix.refine "my labels=data.mtz" model.pdb'):
        assert cp.sanitize_command(command, "phenix.refine") == command
    allow, flags = cp._load_prog_allowlist("phenix.refine")
    assert "labels" not in allow
    assert "nproc" in allow and "high_resolution" in allow


def _registry_command(program, strategy):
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
        command, logs = _registry_command(
            "phenix.refine", {"labels": value, "nproc": 2})
        assert _label_words(command) == [], (value, command)
        noted = [line for line in logs if line.startswith("AMBIGUOUS:")]
        # one line, naming the key and the program
        assert len(noted) == 1, (value, logs)
        assert "'labels'" in noted[0] and "phenix.refine" in noted[0], noted
        assert "refinement.main.nproc=2" in command.split(), command
    # refine's own flag and a dotted path are written as before
    command, logs = _registry_command("phenix.refine", {"obs_labels": "IOBS,SIGIOBS"})
    assert _label_words(command) == ['xray_data.labels="IOBS,SIGIOBS"']
    assert not [line for line in logs if line.startswith("AMBIGUOUS:")]
    command, logs = _registry_command(
        "phenix.refine", {"miller_array.labels.name": "IOBS"})
    assert _label_words(command) == ["miller_array.labels.name=IOBS"]
    # the other short names are passed on as before
    command, logs = _registry_command("phenix.refine", {"job_title": "test"})
    assert "job_title=test" in command.split(), command


def test_other_programs_as_before():
    """Programs without the field handle a labels setting as they did."""
    def inject(program, advice):
        return cp.inject_user_params(
            program + " m.pdb d.mtz", advice, program)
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
        command, logs = _registry_command(program, strategy)
        assert _label_words(command) == expected, (program, command)
    import yaml
    path = os.path.join(_PARENT, "knowledge", "programs.yaml")
    with open(path, encoding="utf-8") as f:
        programs = yaml.safe_load(f)
    assert programs["phenix.refine"]["ambiguous_bare_parameters"] == \
        ["labels", "generate"]
    for program in ("phenix.phaser", "phenix.xtriage", "phenix.autosol",
                    "phenix.autobuild", "phenix.real_space_refine"):
        assert "ambiguous_bare_parameters" not in programs[program], program
    # the YAML checker knows the field
    from agent import yaml_tools
    issues = yaml_tools.validate_yaml_structure(programs, path)
    assert not [message for level, message in issues
                if "ambiguous_bare_parameters" in message], issues
    # ... and says so when the entry is not a list of words
    for wrong in ("labels", ["labels", 3], {"labels": True}):
        issues = yaml_tools._validate_programs(
            {"programs": {"phenix.refine": {
                "description": "x", "ambiguous_bare_parameters": wrong}}})
        assert [message for level, message in issues
                if level == "error"
                and "ambiguous_bare_parameters must be a list" in message], \
            (wrong, issues)


def test_ambiguous_bare_parameters_reads_the_entry():
    """A list of words, lower case; one word alone counts; no entry: none."""
    f = cp.ambiguous_bare_parameters
    # not a set the caller could change
    for entry in ({"ambiguous_bare_parameters": ["labels"]},
                  {"ambiguous_bare_parameters": "labels"}, {}, None):
        assert isinstance(f(entry), frozenset), entry
    assert f({"ambiguous_bare_parameters": ["Labels", "x", 3]}) == \
        frozenset(["labels", "x"])
    assert f({"ambiguous_bare_parameters": {"labels": True}}) == frozenset()
    # a word written without the list keeps the fix on
    assert f({"ambiguous_bare_parameters": "Labels"}) == frozenset(["labels"])
    assert f({}) == frozenset()
    assert f(None) == frozenset()
    from knowledge.yaml_loader import get_program
    assert f(get_program("phenix.refine")) == \
        frozenset(["labels", "generate"])
    assert f(get_program("phenix.phaser")) == frozenset()


def run_all_tests():
    test_a_file_path_with_an_equals_sign_is_kept()
    test_settings_that_start_an_argument_are_cleaned()
    test_advice_labels_are_not_added_bare_to_refine()
    test_bare_labels_are_removed_from_a_refine_command()
    test_strategy_labels_are_not_passed_bare_to_refine()
    test_other_programs_as_before()
    test_ambiguous_bare_parameters_reads_the_entry()


if __name__ == "__main__":
    run_all_tests()
    print("OK")
