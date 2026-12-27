"""A check of the test files themselves.

A second def or class statement of a name replaces the first, so the
first test of that name never runs and nothing says so
(tst_audit_fixes.py had two such pairs).  This test reads every test
file as text and fails if one has such a pair; no test file is
imported or run.

What it does not cover: a name that is bound again by an assignment or
an import; a definition inside a function, if or try; a test function
that its own file never calls; a test file that run_all_tests.py does
not run.
"""

from __future__ import absolute_import, division, print_function

import ast
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))

_DEFINITIONS = (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)


def _test_files():
    return sorted(
        name for name in os.listdir(_HERE)
        if name.startswith("tst_") and name.endswith(".py"))


def _read(name):
    with open(os.path.join(_HERE, name), encoding="utf-8") as f:
        return f.read()


def _defined_twice(text):
    """Names that a def or class statement defines more than once in
    one scope of this source: the module itself, or the body of a
    class, at any depth of nesting.  A definition directly inside a
    function, if, try, with or loop is not counted: there a second
    definition can be meant."""
    def _repeats(body, prefix):
        seen = set()
        found = []
        for node in body:
            if isinstance(node, _DEFINITIONS):
                if node.name in seen:
                    found.append(prefix + node.name)
                seen.add(node.name)
        return found
    tree = ast.parse(text)
    found = _repeats(tree.body, "")
    for node in ast.walk(tree):
        if isinstance(node, ast.ClassDef):
            found.extend(_repeats(node.body, node.name + "."))
    return found


def test_scan_finds_a_second_definition():
    """The scan reports a repeated function, method and class, also in
    a nested class, and nothing in a source without one."""
    print("Test: scan_finds_a_second_definition")
    twice = (
        "def test_a():\n    pass\n"
        "def helper():\n    pass\n"
        "def test_a():\n    pass\n"
        "class T(object):\n"
        "    def test_m(self):\n        pass\n"
        "    def test_m(self):\n        pass\n"
        "    class Inner(object):\n"
        "        def test_n(self):\n            pass\n"
        "        async def test_n(self):\n            pass\n"
        "class T(object):\n    pass\n")
    assert _defined_twice(twice) == [
        "test_a", "T", "T.test_m", "Inner.test_n"], _defined_twice(twice)
    once = (
        "def test_a():\n    pass\n"
        "class T(object):\n    def test_a(self):\n        pass\n"
        "try:\n    from x import helper\n"
        "except ImportError:\n    def helper():\n        pass\n"
        "def helper2():\n    def test_a():\n        pass\n")
    assert _defined_twice(once) == [], _defined_twice(once)
    print("  PASS")


def test_no_name_is_defined_twice():
    """No test file defines a function or class twice in one scope."""
    print("Test: no_name_is_defined_twice")
    files = _test_files()
    assert len(files) > 100, "only %d test files found" % len(files)
    found = []
    for name in files:
        for repeated in _defined_twice(_read(name)):
            found.append("%s: %s" % (name, repeated))
    assert not found, (
        "defined twice, so the first definition never runs: %s" %
        "; ".join(found))
    print("  PASS")


def run_all_tests():
    tests = [
        test_scan_finds_a_second_definition,
        test_no_name_is_defined_twice,
    ]
    failed = 0
    for test in tests:
        try:
            test()
        except Exception as e:
            failed += 1
            print("  FAIL: %s: %s" % (test.__name__, e))
    print()
    print("%d passed, %d failed" % (len(tests) - failed, failed))
    return failed == 0


if __name__ == "__main__":
    sys.exit(0 if run_all_tests() else 1)
