"""Minimal test utilities for the agent test suite."""

import contextlib
import importlib
import sys
import traceback


def assert_equal(a, b, msg=""):
    if a != b:
        raise AssertionError("%s: %r != %r" % (msg or "assert_equal", a, b))


def assert_not_equal(a, b, msg=""):
    if a == b:
        raise AssertionError("%s: %r == %r (expected different)" % (msg or "assert_not_equal", a, b))


def assert_true(val, msg=""):
    if not val:
        raise AssertionError(msg or "Expected True, got %r" % val)


def assert_false(val, msg=""):
    if val:
        raise AssertionError(msg or "Expected False, got %r" % val)


def assert_in(item, container, msg=""):
    if item not in container:
        raise AssertionError(msg or "%r not in %r" % (item, container))


def assert_not_in(item, container, msg=""):
    if item in container:
        raise AssertionError(msg or "%r unexpectedly found in %r" % (item, container))


def assert_none(val, msg=""):
    if val is not None:
        raise AssertionError(msg or "Expected None, got %r" % (val,))


def assert_not_none(val, msg=""):
    if val is None:
        raise AssertionError(msg or "Expected non-None value")


def assert_greater(a, b, msg=""):
    if not (a > b):
        raise AssertionError("%s: %r is not greater than %r" % (msg or "assert_greater", a, b))


def assert_greater_equal(a, b, msg=""):
    if not (a >= b):
        raise AssertionError("%s: %r is not >= %r" % (msg or "assert_greater_equal", a, b))


def assert_less(a, b, msg=""):
    if not (a < b):
        raise AssertionError("%s: %r is not less than %r" % (msg or "assert_less", a, b))


def assert_less_equal(a, b, msg=""):
    if not (a <= b):
        raise AssertionError("%s: %r is not <= %r" % (msg or "assert_less_equal", a, b))


def assert_is_instance(obj, cls, msg=""):
    if not isinstance(obj, cls):
        raise AssertionError(msg or "Expected instance of %s, got %s" % (cls.__name__, type(obj).__name__))


def assert_raises(exc_type, fn, *args, **kwargs):
    try:
        fn(*args, **kwargs)
    except exc_type:
        return
    except Exception as e:
        raise AssertionError("Expected %s, got %s: %s" % (exc_type.__name__, type(e).__name__, e))
    raise AssertionError("Expected %s but no exception raised" % exc_type.__name__)


def run_tests_with_fail_fast(test_functions=None, verbose=True):
    """Run test functions, stopping on first failure.

    If *test_functions* is None, auto-discover all ``test_*`` functions in the
    caller's global namespace.
    """
    if test_functions is None:
        import inspect
        frame = inspect.stack()[1]
        caller_globals = frame[0].f_globals
        test_functions = [
            v for k, v in sorted(caller_globals.items())
            if k.startswith("test_") and callable(v)
        ]

    passed = 0
    failed = 0
    errors = []
    for fn in test_functions:
        name = fn.__name__
        try:
            fn()
            passed += 1
            if verbose:
                print("  PASS: %s" % name)
        except Exception as e:
            failed += 1
            errors.append((name, e))
            if verbose:
                print("  FAIL: %s — %s" % (name, e))
                traceback.print_exc()
            break  # fail fast

    print("\n%d passed, %d failed" % (passed, failed))
    if errors:
        first_name, first_exc = errors[0]
        summary = "First failure: %s — %s" % (
            first_name, first_exc)
        print(summary)
        # Raise so callers (including run_all_tests.py) detect
        # the failure.  The full traceback was already printed
        # above at the point of failure.
        raise AssertionError(summary)
    return True


# The names under which the intent classifier and the plan generator
# are imported
CLASSIFIER_MODULES = ("libtbx.langchain.agent.intent_classifier",
                      "agent.intent_classifier")
PLAN_GENERATOR_MODULES = ("libtbx.langchain.agent.plan_generator",
                          "agent.plan_generator")


@contextlib.contextmanager
def the_real_classifier():
    """Each test runs, and the plan generator is imported, with the
    real intent classifier under both of its names.  In a run of the
    whole suite, test files that ran before this one
    (tst_after_program_fill_from_raw.py is one) have left a stand-in
    for it in sys.modules; the reader of the directives then finds no
    classifier, reads no intent, and gives no stop, and a test here
    would pass or fail for that and not for the code.  A plan
    generator that was imported before (it keeps the rule for a
    rejection that it found when it was imported) is given the real
    one.  What was there is put back afterwards."""
    before = dict((name, sys.modules.get(name)) for name in CLASSIFIER_MODULES)
    rules = []
    # (an import also names the module in its package: what the package
    # had under that name is put back too, and nothing is left there
    # if it had nothing or was not imported yet)
    nothing = object()

    def package_of(name):
        return sys.modules.get(name.rpartition(".")[0])
    named = dict(
        (name, getattr(package_of(name), "intent_classifier", nothing))
        for name in CLASSIFIER_MODULES)
    for name in CLASSIFIER_MODULES:
        sys.modules.pop(name, None)
    try:
        real = None
        for name in CLASSIFIER_MODULES:
            try:
                real = importlib.import_module(name)
                break
            except ImportError:
                pass
        assert real is not None and hasattr(real, "rejected_at"), real
        # under both names, and in each package that is imported: a
        # reader that takes the classifier from its package ("from
        # agent import intent_classifier") gets the real one too
        for name in CLASSIFIER_MODULES:
            sys.modules[name] = real
            if package_of(name) is not None:
                package_of(name).intent_classifier = real
        for name in CLASSIFIER_MODULES:
            assert sys.modules[name] is real, name
            package = package_of(name)
            assert package is None or package.intent_classifier is real, name
        for name in PLAN_GENERATOR_MODULES:
            generator = sys.modules.get(name)
            if hasattr(generator, "rejected_at") and not any(
                    generator is other for other, rule in rules):
                rules.append((generator, generator.rejected_at))
                generator.rejected_at = real.rejected_at
        yield
    finally:
        for generator, rule in rules:
            generator.rejected_at = rule
        for name in CLASSIFIER_MODULES:
            if before[name] is None:
                sys.modules.pop(name, None)
            else:
                sys.modules[name] = before[name]
        for name in CLASSIFIER_MODULES:
            package = package_of(name)
            if package is None:
                continue
            if named[name] is nothing:
                if hasattr(package, "intent_classifier"):
                    delattr(package, "intent_classifier")
            else:
                package.intent_classifier = named[name]
