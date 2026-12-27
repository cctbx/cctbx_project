"""Minimal test utilities for the agent test suite."""

import re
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


# A line with which a test says that it did not run, or not all of it:
# SKIP, SKIPPED or SKIPPING in capitals at the start of the line, or
# (skip) in parentheses.  Other wordings are not seen ("Phase 7: SKIPPED"),
# and "Skipped stages: ..." is what the agent did, not what the test did.
_SKIP_LINE = re.compile(r"^\W*(SKIP|SKIPPED|SKIPPING)\b|^\s*\(skip(ped)?\)")


def says_skip(line):
    """True if a printed line says that a test, or part of one, was skipped."""
    return _SKIP_LINE.match(line) is not None


class SkipLines(object):
    """A stream that passes everything on and keeps the lines that say SKIP.

    Everything written goes to *stream* unchanged; whatever else is asked
    of this object by name is asked of *stream*, and so are iteration and
    use in a ``with`` statement (all that io streams define).  It is not
    the stream itself: ``sys.stdout is stream`` and isinstance()
    answer differently while it is in place.  ``lines`` holds, stripped,
    the lines that says_skip() accepts.  Only text is read; bytes are
    passed on.  After end() nothing more is read: a caller that kept this
    object as its stream still writes through it.
    """

    def __init__(self, stream):
        self.stream = stream
        self.lines = []
        self._rest = ""
        self._reading = True

    def write(self, text):
        result = self.stream.write(text)
        if self._reading and isinstance(text, str):
            parts = (self._rest + text).split("\n")
            self._rest = parts.pop()
            self._keep(parts)
        return result

    def writelines(self, texts):
        for text in texts:
            self.write(text)

    def end(self):
        """Read a last line that has no end of line, and stop reading."""
        rest, self._rest = self._rest, ""
        self._keep([rest])
        self._reading = False

    def _keep(self, lines):
        self.lines.extend(line.strip() for line in lines if says_skip(line))

    def __getattr__(self, name):
        if name == "stream":  # not set yet: do not ask for it again
            raise AttributeError(name)
        return getattr(self.stream, name)

    # Python does not ask __getattr__ for these.
    def __iter__(self):
        return iter(self.stream)

    def __next__(self):
        return next(self.stream)

    def __enter__(self):
        # A stream gives itself: then give this object, so that what is
        # written to the result is still read.
        entered = self.stream.__enter__()
        return self if entered is self.stream else entered

    def __exit__(self, *exc_info):
        return self.stream.__exit__(*exc_info)


class reading_skip_lines(object):
    """``with reading_skip_lines() as said:`` reads what the block prints.

    sys.stdout is a SkipLines around the stream it was; ``said.lines`` are
    the lines that said SKIP.  At the end sys.stdout is given back, unless
    the block left another stream there: that one stays, as it would
    without the reader.  Where sys.stdout is None (print() does nothing
    then), it stays None and nothing is read.
    """

    def __enter__(self):
        self.saved = sys.stdout
        self.reader = SkipLines(self.saved)
        if self.saved is not None:
            sys.stdout = self.reader
        return self.reader

    def __exit__(self, *exc_info):
        self.reader.end()
        if sys.stdout is self.reader:
            sys.stdout = self.saved
        return False


def run_tests_with_fail_fast(test_functions=None, verbose=True):
    """Run test functions, stopping on first failure.

    If *test_functions* is None, auto-discover all ``test_*`` functions in the
    caller's global namespace.

    A test function that printed a line that says SKIP (see says_skip) is
    not counted as passed: it is listed as NOT ALL RUN, with its first such
    line, and counted apart in the last line.  A skip is not a failure.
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
    not_all_run = 0
    errors = []
    for fn in test_functions:
        name = fn.__name__
        try:
            with reading_skip_lines() as said:
                fn()
            if said.lines:
                not_all_run += 1
                if verbose:
                    print("  NOT ALL RUN: %s said: %s" % (name, said.lines[0]))
            else:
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

    if not_all_run:
        print("\n%d passed, %d failed, %d not all run (they said SKIP)" % (
            passed, failed, not_all_run))
    else:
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
