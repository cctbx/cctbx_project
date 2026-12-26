"""A check of the test files themselves.

A second def or class statement of a name replaces the first, so the
first test of that name never runs and nothing says so
(tst_audit_fixes.py had two such pairs).  This test reads every test
file as text and fails if one has such a pair; no test file is
imported or run.

Every tst_*.py file of the tests folder is read, those of its
sub-folders included (tests/llm).

What it does not cover: a name that is bound again by an assignment or
an import; a definition inside a function, if or try; a second setter,
getter or deleter of one property; a test function that its own file
never calls; a test file that run_all_tests.py does not run.
"""

import ast
import os
import sys
import traceback

_HERE = os.path.dirname(os.path.abspath(__file__))

_DEFINITIONS = (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)


def _test_files():
    """The tst_*.py files of the tests folder and of its sub-folders,
    as paths from the tests folder."""
    found = []
    for folder, _, names in os.walk(_HERE):
        for name in names:
            if name.startswith("tst_") and name.endswith(".py"):
                found.append(os.path.relpath(
                    os.path.join(folder, name), _HERE))
    return sorted(found)


def _read(name):
    with open(os.path.join(_HERE, name), encoding="utf-8") as f:
        return f.read()


def _is_property(node):
    """True for a definition decorated with property."""
    return any(
        isinstance(decorator, ast.Name) and decorator.id == "property"
        for decorator in node.decorator_list)


def _adds_to_its_property(node):
    """True for a definition decorated with <its own name>.setter,
    .getter or .deleter.  Where that name is a property, it adds to the
    property and replaces nothing."""
    return any(
        isinstance(decorator, ast.Attribute)
        and decorator.attr in ("setter", "getter", "deleter")
        and isinstance(decorator.value, ast.Name)
        and decorator.value.id == node.name
        for decorator in node.decorator_list)


def _defined_twice(text):
    """Names that a def or class statement defines more than once in
    one scope of this source: the module itself, or the body of a
    class, at any depth of nesting.  A definition directly inside a
    function, if, try, with or loop is not counted: there a second
    definition can be meant.  Nor is a setter, getter or deleter of a
    property of the same name."""
    def _repeats(body, prefix):
        seen = set()
        properties = set()  # the names that are a property now
        found = []
        for node in body:
            if isinstance(node, _DEFINITIONS):
                adds = (node.name in properties
                        and _adds_to_its_property(node))
                if node.name in seen and not adds:
                    found.append(prefix + node.name)
                seen.add(node.name)
                if adds or _is_property(node):
                    properties.add(node.name)
                else:
                    properties.discard(node.name)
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
        "class T(object):\n    pass\n"
        "class Q(object):\n"
        "    @property\n    def value(self):\n        return 1\n"
        "    def value(self):\n        return 2\n"
        "    @property\n    def other(self):\n        return 1\n"
        "    @value.setter\n    def other(self, new):\n        pass\n"
        # a name that is no longer a property is replaced
        "class R(object):\n"
        "    @property\n    def gone(self):\n        return 1\n"
        "    def gone(self):\n        return 2\n"
        "    @gone.setter\n    def gone(self, new):\n        pass\n"
        # a class is replaced whatever decorates it
        "class Helper(object):\n"
        "    @staticmethod\n    def setter(new_class):\n"
        "        return new_class\n"
        "@Helper.setter\nclass Helper(object):\n    pass\n"
        # ... and so is a name that is not a property
        "@Helper.setter\ndef Helper():\n    pass\n"
        "def plain():\n    pass\n"
        "@plain.setter\ndef plain():\n    pass\n")
    assert _defined_twice(twice) == [
        "test_a", "T", "Helper", "Helper", "plain", "T.test_m", "Q.value",
        "Q.other", "R.gone", "R.gone", "Inner.test_n"], _defined_twice(twice)
    once = (
        "def test_a():\n    pass\n"
        "class T(object):\n    def test_a(self):\n        pass\n"
        "try:\n    from x import helper\n"
        "except ImportError:\n    def helper():\n        pass\n"
        "def helper2():\n    def test_a():\n        pass\n"
        # a property and the parts added to it are one definition
        "class P(object):\n"
        "    @property\n    def value(self):\n        return 1\n"
        "    @value.setter\n    def value(self, new):\n        pass\n"
        "    @value.getter\n    def value(self):\n        return 2\n"
        "    @value.deleter\n    def value(self):\n        pass\n")
    assert _defined_twice(once) == [], _defined_twice(once)
    print("  PASS")


def test_no_name_is_defined_twice():
    """No test file defines a function or class twice in one scope."""
    print("Test: no_name_is_defined_twice")
    files = _test_files()
    assert len(files) > 100, "only %d test files found" % len(files)
    assert [name for name in files if os.sep in name], (
        "no test file of a sub-folder (tests/llm) was found")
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
            traceback.print_exc()
    print()
    print("%d passed, %d failed" % (len(tests) - failed, failed))
    return failed == 0


if __name__ == "__main__":
    sys.exit(0 if run_all_tests() else 1)
