"""Checks of the test files themselves.

Every test file is read as text; none is imported or run.  Every
tst_*.py file of the tests folder is read, those of its sub-folders
included (tests/llm).

1. A second def or class statement of a name replaces the first, so
   the first test of that name never runs and nothing says so
   (tst_audit_fixes.py had two such pairs).

2. A failed test must reach whoever runs the file.  Two forms did not:

   - a main block that catches the failures of its tests, counts
     them, and ends with exit status 0 (fifteen test files): the
     nightly run takes the exit status;
   - a run function that calls another function of its file which
     catches the failures and gives its answer as its result, and
     does not take that result (three test files): the suite takes
     the result of the run function.

   The check rests on three definitions:

   - a failing end is an assert statement, a raise of anything but
     SystemExit, or an exit that is not a successful one.  An exit is
     a call of sys.exit, exit, quit, os._exit or _exit (by exactly
     that name: reporter.exit() is none) or SystemExit raised.  It is
     successful with no status or with the one status 0, False or
     None, written as a literal and not as a keyword argument;
   - an except clause catches a failed test if it is bare or names
     Exception, BaseException or AssertionError, unless one of its own
     statements (not one inside an if, a loop or a with) is a raise or
     an exit that is a failing end.  A clause for another exception
     (ImportError, OSError) does not catch a failed test;
   - a failing end inside a try whose except clauses catch it does
     not count (sys.exit is caught by a bare clause and by one for
     BaseException or SystemExit; os._exit by none).

   A main block is reported if it holds a clause that catches a
   failed test and no failing end that counts.  A function reports by
   its result if it holds such a clause and returns a value.

What it does not cover: a name that is bound again by an assignment or
an import; a definition inside a function, if or try; a second setter,
getter or deleter of one property; a test function that its own file
never calls; a test file that run_all_tests.py does not run; a main
block or run function that loses a failure in another way (a function
that it calls catches the failure and returns nothing, or it takes the
result and does nothing with it).

The second check reads the form of the code, not what it does.  It
also reports sound code of two forms: a main block that catches
Exception around something other than its tests, has no failing end,
and lets the failures of its tests through (name the narrower
exception there); and an except clause all of whose paths end as
failed, none by a statement of its own (an if with a raise on each
side).  And it accepts a main block whose only failing end is reached
on some paths and not on others (``if verbose: sys.exit(1)``).
"""

import ast
import os
import shutil
import sys
import tempfile
import traceback

_HERE = os.path.dirname(os.path.abspath(__file__))

_DEFINITIONS = (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)


def _test_files(top=_HERE):
    """The tst_*.py files of the tests folder (or of `top`) and of its
    sub-folders, as paths from that folder."""
    found = []
    for folder, _, names in os.walk(top):
        for name in names:
            if name.startswith("tst_") and name.endswith(".py"):
                found.append(os.path.relpath(
                    os.path.join(folder, name), top))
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


def _literal(node):
    """(True, value) if `node` is a literal, else (False, None)."""
    try:
        return True, ast.literal_eval(node)
    except (ValueError, TypeError, SyntaxError, MemoryError,
            RecursionError):
        return False, None


def _is_main_block(node):
    """True for an ``if __name__ == "__main__":`` statement, with
    either side first."""
    test = getattr(node, "test", None)
    if not (isinstance(node, ast.If) and isinstance(test, ast.Compare)
            and len(test.ops) == 1 and isinstance(test.ops[0], ast.Eq)):
        return False
    sides = [test.left] + test.comparators
    return (
        any(getattr(side, "id", None) == "__name__" for side in sides)
        and any(_literal(side) == (True, "__main__") for side in sides))


# The exceptions whose except clause catches a failed test (an
# assertion or an error in the tested code), and those whose clause
# catches sys.exit().  A bare clause catches both.
_A_FAILED_TEST = ("Exception", "BaseException", "AssertionError")
_AN_EXIT = ("BaseException", "SystemExit")

# The calls that end the process, as they are written.  An except
# clause can catch the first kind (it raises SystemExit), not the
# second.
_EXITS = ("exit", "quit", "sys.exit")
_HARD_EXITS = ("_exit", "os._exit")


def _name(node):
    """The last name of ``a``, ``a.b`` or ``a.b(...)``; else None."""
    if isinstance(node, ast.Call):
        node = node.func
    if isinstance(node, ast.Attribute):
        return node.attr
    return getattr(node, "id", None)


def _called(node):
    """The function this call names, as it is written: "exit" or
    "sys.exit".  None for anything else (``a.b.c()``, ``f()()``)."""
    function = node.func
    if isinstance(function, ast.Name):
        return function.id
    if (isinstance(function, ast.Attribute)
            and isinstance(function.value, ast.Name)):
        return "%s.%s" % (function.value.id, function.attr)
    return None


def _status_fails(node):
    """False if this ``exit(...)`` or ``SystemExit(...)`` is a
    successful exit: no status (``sys.exit()``, ``raise SystemExit``),
    or the one status 0, False or None written as a literal.  Any
    other status (1, 0.0, a name, two arguments, a keyword argument,
    which none of them takes) ends the process as failed."""
    if getattr(node, "keywords", None):
        return True
    arguments = getattr(node, "args", None)
    if not arguments:
        return False
    if len(arguments) > 1:
        return True
    is_literal, value = _literal(arguments[0])
    return not (is_literal and (
        value is None or (isinstance(value, int) and value == 0)))


def _failing_end(node):
    """The kind of failing end that `node` is, or None:

    - "failure": an assert statement, or a raise of anything but
      SystemExit;
    - "exit": SystemExit raised, or sys.exit, exit or quit called,
      and not a successful exit;
    - "hard exit": os._exit or _exit called, and not a successful
      exit.
    """
    if isinstance(node, ast.Assert):
        return "failure"
    if isinstance(node, ast.Raise):
        if _name(node.exc) != "SystemExit":
            return "failure"
        return "exit" if _status_fails(node.exc) else None
    if isinstance(node, ast.Call) and _status_fails(node):
        if _called(node) in _HARD_EXITS:
            return "hard exit"
        if _called(node) in _EXITS:
            return "exit"
    return None


def _lets_through(handler):
    """True if one of the except clause's own statements (not one
    inside an if, a loop or a with) is a raise or an exit that is a
    failing end: what the clause caught then ends the run as failed."""
    for statement in handler.body:
        if isinstance(statement, ast.Expr):
            statement = statement.value
        if (not isinstance(statement, ast.Assert)
                and _failing_end(statement) is not None):
            return True
    return False


def _swallows(handler, names):
    """True if this except clause catches one of the exceptions `names`
    (a bare clause catches every one) and does not let it through."""
    if handler.type is not None:
        caught = (handler.type.elts if isinstance(handler.type, ast.Tuple)
                  else [handler.type])
        if not set(_name(node) for node in caught) & set(names):
            return False
    return not _lets_through(handler)


def _catches(node):
    """True if `node` holds an except clause that catches a failed
    test: the failure goes no further."""
    return any(
        isinstance(handler, ast.ExceptHandler)
        and _swallows(handler, _A_FAILED_TEST)
        for handler in ast.walk(node))


def _can_fail(node, failure_caught=False, exit_caught=False):
    """True if `node` holds a failing end that no except clause around
    it catches.  A "failure" is caught in a try body whose except
    clauses catch a failed test, an "exit" in one whose clauses catch
    an exit, a "hard exit" nowhere.  The except clauses, else and
    finally of a try are not in its body."""
    kind = _failing_end(node)
    if (kind == "hard exit" or (kind == "failure" and not failure_caught)
            or (kind == "exit" and not exit_caught)):
        return True
    if isinstance(node, ast.Try):
        in_body = (
            failure_caught or any(_swallows(handler, _A_FAILED_TEST)
                                  for handler in node.handlers),
            exit_caught or any(_swallows(handler, _AN_EXIT)
                               for handler in node.handlers))
        return (
            any(_can_fail(inner, *in_body) for inner in node.body)
            or any(_can_fail(inner, failure_caught, exit_caught)
                   for inner in
                   node.handlers + node.orelse + node.finalbody))
    return any(_can_fail(inner, failure_caught, exit_caught)
               for inner in ast.iter_child_nodes(node))


def _main_blocks_that_cannot_fail(text):
    """Line numbers of the main blocks of this source that catch a
    failed test and hold no failing end that counts."""
    return [node.lineno for node in ast.parse(text).body
            if _is_main_block(node) and _catches(node)
            and not _can_fail(node)]


def _returns_a_value(function):
    """True if the function has a return statement with a value other
    than the literal None."""
    for inner in ast.walk(function):
        if isinstance(inner, ast.Return) and inner.value is not None:
            is_literal, value = _literal(inner.value)
            if not (is_literal and value is None):
                return True
    return False


def _dropped_results(text):
    """Places in this source where a run function or the main block
    calls a function that reports by its result, and does not take the
    result.

    A function reports by its result if it catches a failed test and
    returns a value; test functions are left out.  A run function is a
    module-level function whose name starts with ``run``: the suite
    calls those.  Only functions of the same file are followed.
    """
    tree = ast.parse(text)
    functions = dict((node.name, node) for node in tree.body
                     if isinstance(node, ast.FunctionDef))
    reporters = set(
        name for name, function in functions.items()
        if not name.startswith("test")
        and _catches(function) and _returns_a_value(function))
    callers = [(name + "()", function)
               for name, function in sorted(functions.items())
               if name.startswith("run")]
    callers += [("the main block", node) for node in tree.body
                if _is_main_block(node)]
    found = []
    for name, caller in callers:
        for inner in ast.walk(caller):
            if (isinstance(inner, ast.Expr)
                    and isinstance(inner.value, ast.Call)
                    and isinstance(inner.value.func, ast.Name)
                    and inner.value.func.id in reporters):
                found.append("%s drops the result of %s() (line %d)" % (
                    name, inner.value.func.id, inner.lineno))
    return found


def test_test_files_of_sub_folders_are_found():
    """The list of test files holds those of sub-folders, and no file
    that is not named tst_*.py."""
    print("Test: test_files_of_sub_folders_are_found")
    top = tempfile.mkdtemp()
    try:
        os.makedirs(os.path.join(top, "llm", "deeper"))
        for name in ("tst_a.py", "helper.py", "tst_b.txt",
                     os.path.join("llm", "tst_c.py"),
                     os.path.join("llm", "deeper", "tst_d.py")):
            with open(os.path.join(top, name), "w",
                      encoding="utf-8") as f:
                f.write("\n")
        assert _test_files(top) == sorted([
            "tst_a.py", os.path.join("llm", "tst_c.py"),
            os.path.join("llm", "deeper", "tst_d.py")]), _test_files(top)
    finally:
        shutil.rmtree(top, True)
    print("  PASS")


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
    found = []
    for name in files:
        for repeated in _defined_twice(_read(name)):
            found.append("%s: %s" % (name, repeated))
    assert not found, (
        "defined twice, so the first definition never runs: %s" %
        "; ".join(found))
    print("  PASS")


_COUNTS_FAILURES = (
    "import sys\n"
    "def test_a():\n    pass\n"
    "if __name__ == \"__main__\":\n"
    "    f = 0\n"
    "    for fn in [test_a]:\n"
    "        try:\n"
    "            fn()\n"
    "        except Exception as e:\n"
    "            print(\"FAIL\", e)\n"
    "            f += 1\n"
    "    print(\"%d failed\" % f)\n")


def test_scan_finds_a_main_block_that_cannot_fail():
    """The scan reports a main block that counts its failed tests and
    ends with exit status 0, and accepts the ways of ending as
    failed."""
    print("Test: scan_finds_a_main_block_that_cannot_fail")
    scan = _main_blocks_that_cannot_fail
    assert scan(_COUNTS_FAILURES) == [4], scan(_COUNTS_FAILURES)
    for ending in ("    if f:\n        sys.exit(1)\n",
                   "    sys.exit(1 if f else 0)\n",
                   "    sys.exit(f)\n",
                   "    sys.exit(\"%d failed\" % f)\n",
                   "    exit(f)\n",
                   "    quit(f)\n",
                   "    os._exit(f)\n",
                   "    _exit(f)\n",
                   # no successful status: Python exits with 1
                   "    sys.exit(0.0)\n",
                   "    raise SystemExit(0j)\n",
                   "    raise SystemExit(0, \"failed\")\n",
                   "    raise SystemExit(code=0)\n",
                   "    raise SystemExit(0, reason=\"failed\")\n",
                   "    sys.exit(status=0)\n",
                   "    sys.exit(\"\")\n",
                   "    assert not f\n",
                   "    if f:\n        raise SystemExit(1)\n",
                   "    raise SystemExit(f)\n",
                   "    raise SystemExit(\"%d failed\" % f)\n",
                   "    if f:\n        raise RuntimeError(f)\n"):
        assert scan(_COUNTS_FAILURES + ending) == [], ending
    # a successful exit is no failing end, however it is written
    for ending in ("    sys.exit(0)\n",
                   "    sys.exit()\n",
                   "    sys.exit(None)\n",
                   "    sys.exit(False)\n",
                   "    os._exit(0)\n",
                   "    raise SystemExit(0)\n",
                   "    raise SystemExit\n",
                   "    raise SystemExit()\n",
                   "    raise SystemExit(None)\n",
                   "    raise SystemExit(False)\n",
                   "    print(sys.exit)\n",
                   # other functions of these names end nothing
                   "    reporter.exit(1)\n",
                   "    self.app.quit(1)\n",
                   "    sys.modules.exit(1)\n",
                   "    app.sys.exit(1)\n",
                   "    exits(1)\n",
                   "    make()(1)\n"):
        assert scan(_COUNTS_FAILURES + ending) == [4], ending
    # an except clause that raises again catches nothing
    passes_on = (
        "if __name__ == \"__main__\":\n"
        "    try:\n        run()\n"
        "    except Exception:\n        print(\"failed\")\n"
        "        raise\n")
    assert scan(passes_on) == [], scan(passes_on)
    # ... but only by a failing end among its own statements
    counted = "            f += 1\n"
    for added, found in (
            ("            raise\n", []),
            ("            raise RuntimeError(e)\n", []),
            ("            sys.exit(1)\n", []),
            ("            raise SystemExit(1)\n", []),
            ("            raise SystemExit(0)\n", [4]),
            ("            sys.exit(0)\n", [4]),
            # on a condition: the clause still catches, and the block
            # has a failing end only if the clause does not catch that
            ("            if f > 3:\n                raise\n", []),
            ("            if f > 3:\n                sys.exit(1)\n", []),
            ("            if f > 3:\n                sys.exit(0)\n", [4])):
        text = _COUNTS_FAILURES.replace(counted, counted + added)
        assert text != _COUNTS_FAILURES
        assert scan(text) == found, (added, scan(text))
    # without an except clause a failure ends the process
    assert scan("if __name__ == \"__main__\":\n    run()\n") == []
    # what is outside the main block does not make it fail
    outside = _COUNTS_FAILURES + "def helper():\n    sys.exit(1)\n"
    assert scan(outside) == [4], scan(outside)
    assert scan("def test_a():\n    pass\n") == []
    # only the main block is looked at
    for not_main in (
            "try:\n    import x\nexcept ImportError:\n    x = None\n",
            _COUNTS_FAILURES.replace("\"__main__\"", "\"tests.tst_x\""),
            _COUNTS_FAILURES.replace("__name__ ==", "__name__ !="),
            _COUNTS_FAILURES.replace("__name__ ==", "verbose ==")):
        assert scan(not_main) == [], not_main
    # either side of the comparison may come first
    turned = _COUNTS_FAILURES.replace("__name__ == \"__main__\"",
                                      "\"__main__\" == __name__")
    assert turned != _COUNTS_FAILURES and scan(turned) == [4], scan(turned)
    for not_main in ("\"__main__\" == \"__main__\"", "__name__ == __name__",
                     "__name__ == \"__main__\" == __name__"):
        text = _COUNTS_FAILURES.replace("__name__ == \"__main__\"", not_main)
        assert text != _COUNTS_FAILURES and scan(text) == [], not_main
    # a clause for another exception does not catch a failed test
    for other in ("ImportError", "OSError", "(ImportError, OSError)",
                  "KeyError as e"):
        narrow = _COUNTS_FAILURES.replace("Exception as e", other)
        assert narrow != _COUNTS_FAILURES
        assert scan(narrow) == [], other
    for same in ("BaseException", "AssertionError", "builtins.Exception",
                 "(ValueError, AssertionError)"):
        wide = _COUNTS_FAILURES.replace("Exception as e", same + " as e")
        assert scan(wide) == [4], same
    bare = _COUNTS_FAILURES.replace("except Exception as e:", "except:")
    assert scan(bare.replace("print(\"FAIL\", e)", "pass")) == [4]
    # a failing statement that the block itself catches does not count
    caught = (
        "if __name__ == \"__main__\":\n"
        "    f = 0\n"
        "    try:\n"
        "        assert 1 == 2\n"
        "%s"
        "    except %s:\n"
        "        f += 1\n"
        "    print(f)\n")
    for statement, clause, found in (
            ("", "AssertionError", [1]),
            ("        raise ValueError(f)\n", "Exception", [1]),
            ("        sys.exit(1)\n", "BaseException", [1]),
            ("        sys.exit(1)\n", "(SystemExit, Exception)", [1]),
            ("        raise SystemExit(1)\n", "(SystemExit, Exception)",
             [1]),
            # an exit goes through a clause for Exception ...
            ("        sys.exit(1)\n", "Exception", []),
            ("        raise SystemExit(1)\n", "Exception", []),
            # ... and os._exit through every clause
            ("        os._exit(1)\n", "BaseException", [])):
        text = caught % (statement, clause)
        assert scan(text) == found, (text, scan(text))
    # ... but one in the except clause, or after the try, does
    plain = caught % ("", "AssertionError")
    for inside in ("        sys.exit(1)\n", "        raise\n"):
        text = plain.replace("        f += 1\n", "        f += 1\n" + inside)
        assert text != plain and scan(text) == [], text
    assert scan(plain + "    assert not f\n") == [], plain
    # an exit in an except clause is not caught by that clause
    wide = caught % ("", "BaseException")
    text = wide.replace("        f += 1\n",
                        "        f += 1\n        sys.exit(1)\n")
    assert scan(wide) == [1] and scan(text) == [], text
    # what an outer try catches is caught in an inner one too
    nested = (
        "if __name__ == \"__main__\":\n"
        "    f = 0\n"
        "    try:\n"
        "        try:\n"
        "            %s\n"
        "        except KeyError:\n"
        "            pass\n"
        "    except %s:\n"
        "        f += 1\n"
        "    print(f)\n")
    for statement, clause, found in (
            ("assert 1 == 2", "Exception", [1]),
            ("sys.exit(1)", "BaseException", [1]),
            ("sys.exit(1)", "Exception", [])):
        text = nested % (statement, clause)
        assert scan(text) == found, (text, scan(text))
    print("  PASS")


def test_every_main_block_that_catches_can_fail():
    """No test file has a main block that catches the failures of its
    tests and cannot end the process as failed."""
    print("Test: every_main_block_that_catches_can_fail")
    files = _test_files()
    assert len(files) > 100, "only %d test files found" % len(files)
    found = []
    for name in files:
        for line in _main_blocks_that_cannot_fail(_read(name)):
            found.append("%s (line %d)" % (name, line))
    assert not found, (
        "the main block catches failures and has no failing exit, so "
        "the file ends with exit status 0 after a failed test: %s" %
        "; ".join(found))
    print("  PASS")


_REPORTS_BY_RESULT = (
    "def test_a():\n    pass\n"
    "def run_tests_with_fail_fast():\n"
    "    try:\n        test_a()\n"
    "    except Exception as e:\n"
    "        print(\"FAIL\", e)\n        return False\n"
    "    return True\n")


def test_scan_finds_a_dropped_result():
    """The scan reports a run function and a main block that call a
    function which reports by its result and do not take the result."""
    print("Test: scan_finds_a_dropped_result")
    scan = _dropped_results
    dropped = (_REPORTS_BY_RESULT +
               "def run_all_tests():\n    run_tests_with_fail_fast()\n")
    assert scan(dropped) == [
        "run_all_tests() drops the result of run_tests_with_fail_fast()"
        " (line 11)"], scan(dropped)
    in_main = (_REPORTS_BY_RESULT + "if __name__ == \"__main__\":\n"
               "    run_tests_with_fail_fast()\n")
    assert scan(in_main) == [
        "the main block drops the result of run_tests_with_fail_fast()"
        " (line 11)"], scan(in_main)
    turned = in_main.replace("__name__ == \"__main__\"",
                             "\"__main__\" == __name__")
    assert turned != in_main and scan(turned) == scan(in_main), scan(turned)
    for taken in (
            "def run_all_tests():\n"
            "    return run_tests_with_fail_fast()\n",
            "def run_all_tests():\n"
            "    ok = run_tests_with_fail_fast()\n    assert ok\n",
            "if __name__ == \"__main__\":\n"
            "    sys.exit(0 if run_tests_with_fail_fast() else 1)\n",
            # a helper or a test may call it as it likes
            "def helper():\n    run_tests_with_fail_fast()\n",
            "def test_b():\n    run_tests_with_fail_fast()\n"):
        assert scan(_REPORTS_BY_RESULT + taken) == [], taken
    # a function that lets the failure through has no result to take
    lets_through = (
        "def test_a():\n    pass\n"
        "def run_tests():\n    test_a()\n    return True\n"
        "def run_all_tests():\n    run_tests()\n")
    assert scan(lets_through) == [], scan(lets_through)
    # ... also where it catches the failure and raises it again
    raises_again = (
        "import sys\n"
        "def test_a():\n    pass\n"
        "def run_tests(fail_fast=False):\n    try:\n        test_a()\n"
        "    except Exception:\n        print(\"failed\")\n"
        "        raise\n    return True\n"
        "def run_all_tests():\n    run_tests()\n")
    assert scan(raises_again) == [], scan(raises_again)
    # ... or ends the process as failed
    exits = raises_again.replace("        raise\n", "        sys.exit(1)\n")
    assert exits != raises_again and scan(exits) == [], scan(exits)
    # one that raises it again only on a condition does report by its
    # result, and so does one that exits as successful
    for ending in ("        if fail_fast:\n            raise\n"
                   "        return False\n",
                   "        assert True\n        return False\n",
                   "        raise SystemExit(0)\n",
                   "        sys.exit()\n"):
        text = raises_again.replace("        raise\n", ending)
        assert text != raises_again
        found = scan(text)
        assert len(found) == 1 and found[0].startswith(
            "run_all_tests() drops the result of run_tests() (line "
            ), (ending, found)
    # ... and neither has one that catches and returns nothing
    no_result = (
        "def test_a():\n    pass\n"
        "def run_tests():\n    try:\n        test_a()\n"
        "    except Exception:\n        return None\n"
        "def run_all_tests():\n    run_tests()\n")
    assert scan(no_result) == [], scan(no_result)
    # a helper that catches another exception reports nothing
    a_helper = (
        "import os\n"
        "def test_a():\n    pass\n"
        "def run_folder():\n    try:\n        os.mkdir(\"run\")\n"
        "    except FileExistsError:\n        pass\n"
        "    return \"run\"\n"
        "def run_all_tests():\n    run_folder()\n    test_a()\n")
    assert scan(a_helper) == [], scan(a_helper)
    # a test function is not followed
    a_test = (
        "def test_a():\n    try:\n        pass\n"
        "    except Exception:\n        return False\n    return True\n"
        "def run_all_tests():\n    test_a()\n")
    assert scan(a_test) == [], scan(a_test)
    print("  PASS")


def test_no_run_function_drops_a_result():
    """No run function or main block of a test file drops the result
    of a function of its file that reports failures by its result."""
    print("Test: no_run_function_drops_a_result")
    files = _test_files()
    assert len(files) > 100, "only %d test files found" % len(files)
    found = []
    for name in files:
        for dropped in _dropped_results(_read(name)):
            found.append("%s: %s" % (name, dropped))
    assert not found, (
        "a failure reported by a result is lost: %s" % "; ".join(found))
    print("  PASS")


def run_all_tests():
    tests = [
        test_test_files_of_sub_folders_are_found,
        test_scan_finds_a_second_definition,
        test_no_name_is_defined_twice,
        test_scan_finds_a_main_block_that_cannot_fail,
        test_every_main_block_that_catches_can_fail,
        test_scan_finds_a_dropped_result,
        test_no_run_function_drops_a_result,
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
