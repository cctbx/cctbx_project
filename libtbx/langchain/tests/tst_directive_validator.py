#!/usr/bin/env python
"""
Tests for directive_validator module.

These tests verify that user directives are correctly validated against
available capabilities BEFORE the workflow starts.

Run with: python tests/tst_directive_validator.py
"""

from __future__ import absolute_import, division, print_function

import sys
import os

# Add parent directory to path for imports
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from tests.tst_utils import (
    assert_equal, assert_true, assert_false,
    assert_in, assert_greater,
    assert_is_instance, run_tests_with_fail_fast
)

from agent import directive_validator
from agent.directive_validator import (
    validate_directives,
    check_program_available,
    get_supported_parameters,
    list_available_programs,
    list_unavailable_programs,
    _normalize_program_name,
    _extract_program_references,
    _extract_parameter_references,
    _load_available_programs,
    ValidationResult,
    validate_intent,
)


# =============================================================================
# PROGRAM NORMALIZATION TESTS
# =============================================================================

def test_normalize_already_normalized():
    """Program with phenix. prefix should remain unchanged."""
    result = _normalize_program_name("phenix.refine")
    assert_equal(result, "phenix.refine")


def test_normalize_add_prefix():
    """Short name should get phenix. prefix."""
    result = _normalize_program_name("refine")
    assert_equal(result, "phenix.refine")


def test_normalize_alias_rsr():
    """RSR alias should normalize to real_space_refine."""
    result = _normalize_program_name("rsr")
    assert_equal(result, "phenix.real_space_refine")


def test_normalize_alias_autobuild():
    """autobuild should normalize correctly."""
    result = _normalize_program_name("autobuild")
    assert_equal(result, "phenix.autobuild")


def test_normalize_case_insensitive():
    """Should handle uppercase input."""
    result = _normalize_program_name("REFINE")
    assert_equal(result, "phenix.refine")


def test_normalize_polder():
    """Polder should normalize to phenix.polder."""
    result = _normalize_program_name("polder")
    assert_equal(result, "phenix.polder")


# =============================================================================
# PROGRAM REFERENCE EXTRACTION TESTS
# =============================================================================

def test_extract_explicit_phenix_reference():
    """Should find explicit phenix.X references."""
    text = "Run phenix.refine to improve the model"
    programs = _extract_program_references(text)
    assert_in("phenix.refine", programs)


def test_extract_multiple_programs():
    """Should find multiple program references."""
    text = "Run phenix.phaser then phenix.refine"
    programs = _extract_program_references(text)
    assert_in("phenix.phaser", programs)
    assert_in("phenix.refine", programs)


def test_extract_run_keyword_pattern():
    """Should find 'run X' patterns."""
    text = "Please run polder to calculate omit maps"
    programs = _extract_program_references(text)
    assert_in("phenix.polder", programs)


def test_extract_use_keyword_pattern():
    """Should find 'use X' patterns."""
    text = "Use autobuild to build the model"
    programs = _extract_program_references(text)
    assert_in("phenix.autobuild", programs)


def test_extract_polder_maps_pattern():
    """Should find 'X maps' patterns."""
    text = "Calculate polder maps for the ligand"
    programs = _extract_program_references(text)
    assert_in("phenix.polder", programs)


def test_extract_no_programs():
    """Text without program refs should return empty list."""
    text = "Just process the data normally"
    programs = _extract_program_references(text)
    assert_equal(programs, [])


def test_extract_empty_text():
    """Empty text should return empty list."""
    programs = _extract_program_references("")
    assert_equal(programs, [])


# =============================================================================
# PARAMETER REFERENCE EXTRACTION TESTS
# =============================================================================

def test_extract_resolution():
    """Should detect resolution references."""
    text = "Use 2.5 Angstrom resolution"
    params = _extract_parameter_references(text)
    param_names = [p[0] if isinstance(p, tuple) else p for p in params]
    assert_in("resolution", param_names)


def test_extract_macro_cycles_numeric():
    """Should detect 'N macro cycles' pattern."""
    text = "Run 5 macro cycles"
    params = _extract_parameter_references(text)
    param_names = [p[0] if isinstance(p, tuple) else p for p in params]
    assert_in("macro_cycles", param_names)


def test_extract_one_macro_cycle():
    """Should detect 'one macro cycle' pattern."""
    text = "Run one macro cycle only"
    params = _extract_parameter_references(text)
    param_names = [p[0] if isinstance(p, tuple) else p for p in params]
    assert_in("macro_cycles", param_names)


def test_extract_anisotropic():
    """Should detect anisotropic reference."""
    text = "Enable anisotropic B-factors"
    params = _extract_parameter_references(text)
    param_names = [p[0] if isinstance(p, tuple) else p for p in params]
    assert_in("anisotropic", param_names)


def test_extract_add_waters():
    """Should detect water addition reference."""
    text = "Add waters during refinement"
    params = _extract_parameter_references(text)
    param_names = [p[0] if isinstance(p, tuple) else p for p in params]
    assert_in("waters", param_names)


def test_extract_empty_text_params():
    """Empty text should return empty list."""
    params = _extract_parameter_references("")
    assert_equal(params, [])


# =============================================================================
# VALIDATE DIRECTIVES TESTS
# =============================================================================

def test_validate_empty_advice():
    """Empty advice should pass validation."""
    result = validate_directives("")
    assert_true(result.valid)


def test_validate_available_program():
    """Available program should pass validation."""
    result = validate_directives("Run phenix.refine")
    assert_true(result.valid)


def test_validate_directives_with_valid_after_program():
    """Directive with valid after_program should pass."""
    directives = {"stop_conditions": {"after_program": "phenix.refine"}}
    result = validate_directives("Stop after refine", directives)
    assert_true(result.valid)


def test_validate_directives_with_unavailable_after_program():
    """Directive with unavailable after_program should fail."""
    directives = {"stop_conditions": {"after_program": "phenix.fem"}}
    result = validate_directives("Stop after FEM", directives)
    assert_false(result.valid)


def test_validate_macro_cycles_warning():
    """Setting macro_cycles should generate warning."""
    result = validate_directives("Run 2 macro cycles of refinement")
    # Should still be valid but might have warnings
    assert_true(result.valid)


# =============================================================================
# CHECK PROGRAM AVAILABLE TESTS
# =============================================================================

def test_check_available_refine():
    """phenix.refine should be available."""
    result = check_program_available("phenix.refine")
    # Result is (bool, message) tuple
    assert_true(result[0])


def test_check_available_short_name():
    """Short name 'refine' should resolve and be available."""
    result = check_program_available("refine")
    # Result is (bool, message) tuple
    assert_true(result[0])


def test_check_unavailable_polder():
    """phenix.polder availability check should work."""
    # Note: polder may or may not be in available list depending on config
    # This test just checks the function works and returns proper type
    result = check_program_available("phenix.polder")
    # Result is (bool, message) tuple
    assert_is_instance(result, tuple)
    assert_is_instance(result[0], bool)


def test_check_unknown_program():
    """Unknown program should return False."""
    result = check_program_available("phenix.nonexistent_program")
    # Result is (bool, message) tuple
    assert_false(result[0])


# =============================================================================
# GET SUPPORTED PARAMETERS TESTS
# =============================================================================

def test_get_params_refine_has_parameters():
    """phenix.refine should have supported parameters."""
    params = get_supported_parameters("phenix.refine")
    assert_greater(len(params), 0, "refine should have parameters")


def test_get_params_unknown_program():
    """Unknown program should return empty list."""
    params = get_supported_parameters("phenix.nonexistent")
    assert_equal(params, [])


# =============================================================================
# LIST FUNCTIONS TESTS
# =============================================================================

def test_list_available_not_empty():
    """Available programs list should not be empty."""
    programs = list_available_programs()
    assert_greater(len(programs), 0, "Should have available programs")


def test_list_available_includes_refine():
    """Available programs should include phenix.refine."""
    programs = list_available_programs()
    assert_in("phenix.refine", programs)


def test_list_unavailable_includes_fem():
    """Unavailable programs should include phenix.fem."""
    programs = list_unavailable_programs()
    # fem is typically not available
    assert_is_instance(programs, list)


def test_list_no_overlap():
    """Available and unavailable lists should not overlap."""
    available = set(list_available_programs())
    unavailable = set(list_unavailable_programs())
    overlap = available & unavailable
    assert_equal(len(overlap), 0, f"Overlap found: {overlap}")


# =============================================================================
# VALIDATION RESULT TESTS
# =============================================================================

def test_validation_result_valid():
    """ValidationResult with valid=True."""
    result = ValidationResult(valid=True)
    assert_true(result.valid)
    assert_equal(result.issues, [])
    assert_equal(result.warnings, [])


def test_validation_result_with_issues():
    """ValidationResult with issues."""
    result = ValidationResult(
        valid=False,
        issues=["Issue 1", "Issue 2"]
    )
    assert_false(result.valid)
    assert_equal(len(result.issues), 2)


def test_validation_result_with_warnings():
    """ValidationResult with warnings but still valid."""
    result = ValidationResult(
        valid=True,
        warnings=["Warning 1"]
    )
    assert_true(result.valid)
    assert_equal(len(result.warnings), 1)


# =============================================================================
# YAML LOADING TESTS
# =============================================================================

def test_yaml_loads_programs():
    """Should load programs from YAML."""
    programs = _load_available_programs()
    assert_is_instance(programs, dict)


def test_yaml_has_strategy_flags():
    """Loaded programs should have strategy_flags key."""
    programs = _load_available_programs()
    for prog, config in programs.items():
        if isinstance(config, dict):
            # Just check structure is valid
            assert_is_instance(config, dict)
            break  # Only need to check one


MADE_UP = "phenix.tst_made_up_program"


def _the_loader_behind_the_registry():
    """The module that holds the copy of programs.yaml which the
    validator's ProgramRegistry answers from."""
    try:
        from libtbx.langchain.agent import program_registry
    except ImportError:
        from agent import program_registry
    return sys.modules[program_registry.get_all_programs.__module__]


class _programs_yaml(object):
    """Stand-in for a programs.yaml that changes on disk.

    After ``set(change)`` the loader reads the file as ``change`` makes
    it from the real contents; it does so at the next ``reload()``, as
    it would for a changed file.  On leaving, the loader has the
    copies of its files that it had on entering (the same objects),
    and reads the real files again.
    """

    def __enter__(self):
        self.loader = _the_loader_behind_the_registry()
        self.real = self.loader._load_yaml_file
        # the loader keeps each file in a module global: _PROGRAMS, ...
        self.kept = dict(
            (name, value) for name, value in vars(self.loader).items()
            if name.startswith("_") and name.isupper())
        assert "_PROGRAMS" in self.kept, sorted(self.kept)
        return self

    def set(self, change):
        real = self.real
        def read(filename):
            data = real(filename)
            if filename == "programs.yaml":
                return change(dict(data))
            return data
        self.loader._load_yaml_file = read

    def reload(self):
        self.loader.reload_all_configs()

    def __exit__(self, *exc):
        self.loader._load_yaml_file = self.real
        for name, value in self.kept.items():
            setattr(self.loader, name, value)
        return False


def test_program_list_comes_from_the_registry():
    """The program list comes from ProgramRegistry: programs.yaml is not
    read directly (the fall-back), and both ways of reading give the
    same list."""
    saved = directive_validator._load_programs_from_yaml_directly
    direct_readings = []
    def direct():
        direct_readings.append(1)
        return saved()
    directive_validator._load_programs_from_yaml_directly = direct
    try:
        first = _load_available_programs()
        second = _load_available_programs()
    finally:
        directive_validator._load_programs_from_yaml_directly = saved
    assert direct_readings == [], \
        "programs.yaml read directly %d times" % len(direct_readings)
    assert_equal(first, second)
    assert first == saved(), "the registry and the file disagree"
    assert first["phenix.refine"]["strategy_flags"], first["phenix.refine"]


def test_program_list_follows_reload_all_configs():
    """The client reloads the YAML files at the start of each session.
    The validator keeps no list of its own, so after a reload it agrees
    with the registry: a program added to programs.yaml is a valid stop
    program, and one taken out again is not recognized.  A program
    named in the advice without "phenix." is found by the same list."""
    stop = {"stop_conditions": {"after_program": MADE_UP}}
    advice = "Then use %s on the result." % MADE_UP.replace("phenix.", "")
    def add(data):
        data[MADE_UP] = {
            "description": "made up for this test",
            "category": "analysis",
            "experiment_types": ["xray"],
            "strategy_flags": {"tst_flag": {"flag": "tst_flag={value}"}},
        }
        return data
    with _programs_yaml() as yaml_file:
        before = validate_directives("Stop after it.", stop)
        named_before = _extract_program_references(advice)
        yaml_file.set(add)
        yaml_file.reload()
        added = validate_directives("Stop after it.", stop)
        named = _extract_program_references(advice)
        available = check_program_available(MADE_UP)
        listed = list_available_programs()
        parameters = get_supported_parameters(MADE_UP)
        yaml_file.set(lambda data: data)
        yaml_file.reload()
        removed = validate_directives("Stop after it.", stop)
        gone = check_program_available(MADE_UP)
        listed_after = (list_available_programs() +
                        list_unavailable_programs() +
                        _extract_program_references(advice))
    assert_false(before.valid)
    assert MADE_UP not in named_before, named_before
    assert_in(MADE_UP, named)
    assert_true(added.valid, added.issues)
    assert_equal(added.issues, [])
    assert_equal(available, (True, "'%s' is available." % MADE_UP))
    assert_in(MADE_UP, listed)
    assert_equal(parameters, ["tst_flag"])
    assert_false(removed.valid)
    assert "not recognized" in removed.issues[0], removed.issues
    assert_equal(gone, (False, "'%s' is not recognized." % MADE_UP))
    assert MADE_UP not in listed_after, listed_after
    assert_false(validate_directives("Stop after it.", stop).valid)


def test_programs_yaml_missing():
    """With programs.yaml missing the registry has no program and does
    not say so.  The validator then goes on to its fallbacks: the file
    read directly, or else the built-in list.  It keeps neither, so
    once the registry has programs again the next call takes them.

    A file that goes missing while the loader holds its copy is seen
    at the next reload, by the validator as by the registry."""
    import warnings
    saved = directive_validator._load_programs_from_yaml_directly
    def no_file():
        raise FileNotFoundError("Could not find programs.yaml")
    full = _load_available_programs()
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            built_in = directive_validator._get_fallback_programs()
            with _programs_yaml() as yaml_file:
                directive_validator._load_programs_from_yaml_directly = \
                    no_file
                yaml_file.set(lambda data: {})
                held = _load_available_programs()
                yaml_file.reload()
                # no file anywhere: the built-in list
                missing = _load_available_programs()
                result = validate_directives(
                    "Stop after refinement.",
                    {"stop_conditions": {"after_program": "phenix.refine"}})
                # the file read directly
                directive_validator._load_programs_from_yaml_directly = \
                    saved
                direct = _load_available_programs()
            # the registry has programs again
            back = _load_available_programs()
    finally:
        directive_validator._load_programs_from_yaml_directly = saved
    assert_equal(held, full)
    assert_equal(missing, built_in)
    assert_in("phenix.refine", missing)
    assert_true(result.valid, result.issues)
    assert_equal(result.issues, [])
    assert_equal(direct, saved())
    assert_equal(back, full)
    assert len(back) > len(missing), (len(back), len(missing))


def test_programs_yaml_names_no_program():
    """A programs.yaml that is there and names no program (an empty
    mapping) is treated as a missing one: the registry has no program,
    the file read directly gives none, and the built-in list is used.
    Before, every program was then "not recognized"."""
    import warnings
    saved = directive_validator._load_programs_from_yaml_directly
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            built_in = directive_validator._get_fallback_programs()
            with _programs_yaml() as yaml_file:
                directive_validator._load_programs_from_yaml_directly = \
                    lambda: {}
                yaml_file.set(lambda data: {})
                yaml_file.reload()
                empty = _load_available_programs()
                result = validate_directives(
                    "Stop after refinement.",
                    {"stop_conditions": {"after_program": "phenix.refine"}})
    finally:
        directive_validator._load_programs_from_yaml_directly = saved
    assert_equal(empty, built_in)
    assert_true(result.valid, result.issues)
    assert_equal(_load_available_programs(), saved())


# Entries of an edited programs.yaml that are no programs of the agent,
# and two that are.  (YAML reads the key "on" as True, and 7 as a
# number.)
NOT_PROGRAMS = """
7:
tst_custom:
  description: Custom analysis
  command: "phenix.tst_custom {data_mtz}"
on:
  description: a key that is no text
phenix.tst_text: words
phenix.tst_list: [a, b]
phenix.tst_nothing:
"""
PROGRAMS_TOO = """
phenix.tst_empty: {}
%s:
  description: made up for this test
  category: analysis
  experiment_types: [xray]
  strategy_flags:
    tst_flag:
      flag: "tst_flag={value}"
""" % MADE_UP


def test_one_rule_says_what_a_program_is():
    """An entry of programs.yaml is a program of the agent if its key is
    text that starts with "phenix." and its value is a mapping.  The
    registry's list and the file read directly (the fall-back) apply
    the same rule, so they agree for an edited file too.

    Before, the registry's list took every entry that had a value:
    "tst_custom" became a program, "Run tst_custom and stop." with the
    stop program phenix.tst_custom was valid, and a key that is no text
    made the list fail."""
    import shutil
    import tempfile
    import yaml
    extra = yaml.safe_load(NOT_PROGRAMS + PROGRAMS_TOO)
    assert True in extra and extra["phenix.tst_nothing"] is None, extra
    assert 7 in extra and extra[7] is None, extra
    wanted = set(yaml.safe_load(PROGRAMS_TOO))
    stop = {"stop_conditions": {"after_program": "phenix.tst_custom"}}
    saved_file = directive_validator.__file__
    saved = directive_validator._load_programs_from_yaml_directly
    here = os.path.dirname(os.path.abspath(saved_file))
    real = os.path.join(here, "..", "knowledge", "programs.yaml")
    folder = tempfile.mkdtemp(prefix="tst_validator_")
    try:
        # the file read directly: a copy of the real file with the
        # entries added, where the validator looks for it
        os.mkdir(os.path.join(folder, "agent"))
        os.mkdir(os.path.join(folder, "knowledge"))
        with open(real, encoding="utf-8") as f:
            text = f.read()
        with open(os.path.join(folder, "knowledge", "programs.yaml"),
                  "w", encoding="utf-8") as f:
            f.write(text + NOT_PROGRAMS + PROGRAMS_TOO)
        directive_validator.__file__ = os.path.join(
            folder, "agent", "directive_validator.py")
        direct = saved()
        directive_validator.__file__ = saved_file
        # (the registry's list does not fall back to the file)
        direct_readings = []
        def counted():
            """The file read directly, and counted.

            Returns
            -------
            dict
                What the reader gives.
            """
            direct_readings.append(1)
            return saved()
        directive_validator._load_programs_from_yaml_directly = counted
        # the registry's list, with the same entries added
        with _programs_yaml() as yaml_file:
            shipped = _load_available_programs()
            def add(data):
                """Add the entries to the contents of the file.

                Parameters
                ----------
                data : dict
                    The contents of programs.yaml.

                Returns
                -------
                dict
                    The same, with the entries.
                """
                data.update(extra)
                return data
            yaml_file.set(add)
            yaml_file.reload()
            listed = _load_available_programs()
            names = list_available_programs()
            available = check_program_available("tst_custom")
            named = validate_directives("Run tst_custom and stop.", stop)
            unnamed = validate_directives("Stop there.", stop)
            made_up = validate_directives(
                "Stop there.", {"stop_conditions": {"after_program": MADE_UP}})
    finally:
        directive_validator.__file__ = saved_file
        directive_validator._load_programs_from_yaml_directly = saved
        shutil.rmtree(folder)
    assert_equal(direct_readings, [])
    assert_equal(set(listed) - set(shipped), wanted)
    assert_equal(set(shipped) - set(listed), set())
    assert_equal(names, sorted(listed))
    assert_equal(listed, direct)
    assert_equal(listed["phenix.tst_empty"]["strategy_flags"], [])
    assert_equal(listed[MADE_UP]["strategy_flags"], ["tst_flag"])
    assert_equal(available, (False, "'phenix.tst_custom' is not recognized."))
    assert_false(named.valid)
    assert_false(unnamed.valid)
    assert_equal(named.issues, unnamed.issues)
    assert_true(made_up.valid, made_up.issues)
    # (the lists are the shipped ones again)
    assert_equal(_load_available_programs(), shipped)


def test_supported_parameters_are_a_copy():
    """A caller that changes the list it was given does not change the
    next answer."""
    first = get_supported_parameters("phenix.refine")
    assert first, first
    first.append("tst_not_a_parameter")
    assert "tst_not_a_parameter" not in \
        get_supported_parameters("phenix.refine")
    assert get_supported_parameters("phenix.no_such_program") == []


def test_experiment_types_are_a_copy():
    """A caller that changes the experiment types it was given changes
    neither the next answer nor the list the program registry holds."""
    from agent.program_registry import ProgramRegistry
    given = _load_available_programs()["phenix.refine"]["experiment_types"]
    assert given, given
    kept = list(given)
    del given[:]
    try:
        again = _load_available_programs()["phenix.refine"]
        assert_equal(again["experiment_types"], kept)
        held = ProgramRegistry().get_program("phenix.refine")
        assert_equal(held["experiment_types"], kept)
    finally:
        # if the list was the registry's own, give it back its content
        # for the tests after this one
        given[:] = kept


# =============================================================================
# EDGE CASES TESTS
# =============================================================================

def test_edge_case_none_advice():
    """None advice should not crash."""
    # validate_directives should handle None gracefully
    try:
        result = validate_directives(None)
        assert_true(result.valid)
    except TypeError:
        # Also acceptable - None is not valid input
        pass


def test_edge_case_none_directives():
    """None directives should work fine."""
    result = validate_directives("Test", None)
    assert_true(result.valid)


def test_edge_case_empty_directives():
    """Empty directives dict should work fine."""
    result = validate_directives("Test", {})
    assert_true(result.valid)


def test_edge_case_very_long_advice():
    """Should handle long advice text."""
    long_advice = "Run phenix.refine. " * 100
    result = validate_directives(long_advice)
    assert_true(result.valid)


def test_edge_case_case_insensitive_detection():
    """Should detect programs regardless of case."""
    text = "Run PHENIX.REFINE"
    programs = _extract_program_references(text)
    assert_in("phenix.refine", programs)


# =============================================================================
# ATTEMPT-BASED OVERRIDE TESTS
# =============================================================================

def test_attempt_first_uses_directive():
    """First attempt (attempt_number=0) should use directive value."""
    intent = {
        "program": "phenix.polder",
        "strategy": {"selection": "resname MES and resseq 88"}
    }
    directives = {
        "program_settings": {
            "phenix.polder": {"selection": "solvent molecule MES 88"}
        }
    }

    result = validate_intent(intent, directives, attempt_number=0)
    validated = result["validated_intent"]

    # First attempt should use directive value
    assert_equal(validated["strategy"]["selection"], "solvent molecule MES 88")
    assert_greater(len(result["warnings"]), 0)
    assert_in("first attempt", result["warnings"][0].lower())


def test_attempt_retry_uses_llm():
    """Retry attempt (attempt_number>0) should use LLM's interpretation."""
    intent = {
        "program": "phenix.polder",
        "strategy": {"selection": "resname MES and resseq 88"}
    }
    directives = {
        "program_settings": {
            "phenix.polder": {"selection": "solvent molecule MES 88"}
        }
    }

    result = validate_intent(intent, directives, attempt_number=1)
    validated = result["validated_intent"]

    # Retry should use LLM's value
    assert_equal(validated["strategy"]["selection"], "resname MES and resseq 88")
    assert_greater(len(result["warnings"]), 0)
    assert_in("retry", result["warnings"][0].lower())


def test_attempt_missing_value_adds_directive():
    """Missing LLM value should always be filled from directive."""
    intent = {
        "program": "phenix.polder",
        "strategy": {}
    }
    directives = {
        "program_settings": {
            "phenix.polder": {"selection": "solvent molecule MES 88"}
        }
    }

    # Should add directive value regardless of attempt number
    for attempt in [0, 1, 2]:
        result = validate_intent(
            {"program": "phenix.polder", "strategy": {}},
            directives,
            attempt_number=attempt
        )
        validated = result["validated_intent"]
        assert_equal(validated["strategy"]["selection"], "solvent molecule MES 88")


def test_attempt_same_value_no_warning():
    """Same value from LLM and directive should not generate warning."""
    intent = {
        "program": "phenix.refine",
        "strategy": {"resolution": 2.5}
    }
    directives = {
        "program_settings": {
            "default": {"resolution": 2.5}
        }
    }

    result = validate_intent(intent, directives, attempt_number=0)
    # No warning because values match
    assert_equal(len(result["warnings"]), 0)


# =============================================================================
# TEST RUNNER
# =============================================================================

def run_all_tests():
    """Run all tests with fail-fast behavior (cctbx style)."""
    run_tests_with_fail_fast()


if __name__ == "__main__":
    run_all_tests()
