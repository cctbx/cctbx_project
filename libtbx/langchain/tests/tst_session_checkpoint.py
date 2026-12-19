"""
Tests for AgentSession.save(): a save that fails part-way must leave the
previous session file (the checkpoint) readable and unchanged, except
where the file had to be written in place and its previous bytes could
not be put back.

Run with: python tests/tst_session_checkpoint.py
"""

import atexit
import contextlib
import errno
import io
import os
import shutil
import stat
import sys
import tempfile
from unittest import mock

# Add parent directory to path for imports
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from tests.tst_utils import (
    assert_equal, assert_true,
    run_tests_with_fail_fast
)

from agent.session import AgentSession


def _new_work_dir(name):
    """Make an empty directory for one test under the current directory,
    with a name no other run has; it is removed when the process ends."""
    work_dir = tempfile.mkdtemp(
        prefix="tst_session_checkpoint_%s_" % name, dir=os.getcwd())
    atexit.register(shutil.rmtree, work_dir, True)
    return work_dir


def _saved_session(work_dir):
    """Session with one saved cycle and an R-free lock; returns its bytes."""
    session = AgentSession(session_dir=work_dir)
    session.data["cycles"].append({"cycle_number": 1, "program": "phenix.xtriage"})
    session.data["rfree_mtz"] = "/data/first_rfree.mtz"
    session.save()
    with open(session.session_file, "rb") as f:
        return session, f.read()


def _read(path):
    with open(path, "rb") as f:
        return f.read()


def test_failed_serialization_keeps_previous_checkpoint():
    """A value json cannot write stops json.dump after part of the file."""
    work_dir = _new_work_dir("serialization")
    session, good_bytes = _saved_session(work_dir)
    session.data["cycles"].append({"cycle_number": 2, "bad": {1, 2}})
    session.save()  # prints a warning; must not damage the file
    assert_equal(_read(session.session_file), good_bytes)
    reloaded = AgentSession(session_dir=work_dir)
    assert_equal(len(reloaded.data["cycles"]), 1)
    assert_equal(reloaded.data["rfree_mtz"], "/data/first_rfree.mtz")
    assert_equal(os.listdir(work_dir), ["agent_session.json"])


def test_failed_sync_keeps_previous_checkpoint():
    """A full disk reported at fsync must not replace the checkpoint."""
    work_dir = _new_work_dir("sync")
    session, good_bytes = _saved_session(work_dir)
    session.data["cycles"].append({"cycle_number": 2})
    with mock.patch("os.fsync",
                    side_effect=OSError(errno.ENOSPC, "No space left")):
        session.save()
    assert_equal(_read(session.session_file), good_bytes)
    assert_equal(os.listdir(work_dir), ["agent_session.json"])


def test_successful_save_replaces_checkpoint_and_keeps_mode():
    work_dir = _new_work_dir("mode")
    session, good_bytes = _saved_session(work_dir)
    os.chmod(session.session_file, 0o640)
    session.data["cycles"].append({"cycle_number": 2})
    session.save()
    reloaded = AgentSession(session_dir=work_dir)
    assert_equal(len(reloaded.data["cycles"]), 2)
    if os.name != "nt":
        mode = stat.S_IMODE(os.stat(session.session_file).st_mode)
        assert_equal(mode, 0o640)
    assert_equal(os.listdir(work_dir), ["agent_session.json"])


def test_first_save_mode_follows_umask():
    """A new session file gets the usual mode, not an owner-only one."""
    if os.name == "nt":
        return
    work_dir = _new_work_dir("first")
    plain = os.path.join(work_dir, "plain.txt")
    with open(plain, "w", encoding="utf-8") as f:
        f.write("x")
    session = AgentSession(session_dir=work_dir)
    session.save()
    assert_equal(stat.S_IMODE(os.stat(session.session_file).st_mode),
                 stat.S_IMODE(os.stat(plain).st_mode))


def test_save_through_symlink_keeps_link():
    if os.name == "nt":
        return
    work_dir = _new_work_dir("symlink")
    real_dir = os.path.join(work_dir, "real")
    os.makedirs(real_dir)
    session, good_bytes = _saved_session(real_dir)
    link = os.path.join(work_dir, "agent_session.json")
    os.symlink(session.session_file, link)
    linked = AgentSession(session_file=link)
    linked.data["cycles"].append({"cycle_number": 2})
    linked.save()
    assert_true(os.path.islink(link))
    reloaded = AgentSession(session_dir=real_dir)
    assert_equal(len(reloaded.data["cycles"]), 2)


def test_save_in_read_only_directory_still_saves():
    """No temporary file can be made there; the save must still happen."""
    if os.name == "nt" or os.geteuid() == 0:
        return
    work_dir = _new_work_dir("read_only_dir")
    session, good_bytes = _saved_session(work_dir)
    session.data["cycles"].append({"cycle_number": 2})
    os.chmod(work_dir, 0o555)
    try:
        session.save()
        reloaded = AgentSession(session_dir=work_dir)
    finally:
        os.chmod(work_dir, 0o755)
    assert_equal(len(reloaded.data["cycles"]), 2)


def test_unserializable_data_in_read_only_directory_keeps_checkpoint():
    """The in-place route must not truncate the file either."""
    if os.name == "nt" or os.geteuid() == 0:
        return
    work_dir = _new_work_dir("read_only_dir_bad")
    session, good_bytes = _saved_session(work_dir)
    session.data["cycles"].append({"cycle_number": 2, "bad": {1, 2}})
    os.chmod(work_dir, 0o555)
    try:
        session.save()
    finally:
        os.chmod(work_dir, 0o755)
    assert_equal(_read(session.session_file), good_bytes)
    assert_equal(os.listdir(work_dir), ["agent_session.json"])


def test_temporary_file_is_made_beside_the_session_file():
    """A rename is atomic only within one folder."""
    work_dir = _new_work_dir("beside")
    session, good_bytes = _saved_session(work_dir)
    session.data["cycles"].append({"cycle_number": 2})
    real_mkstemp = tempfile.mkstemp
    folders = []

    def recording_mkstemp(*args, **kwargs):
        folders.append(kwargs.get("dir"))
        return real_mkstemp(*args, **kwargs)

    with mock.patch("tempfile.mkstemp", side_effect=recording_mkstemp):
        session.save()
    assert_equal(folders, [os.path.realpath(work_dir)])
    assert_equal(len(AgentSession(session_dir=work_dir).data["cycles"]), 2)


def test_save_when_mode_cannot_be_copied_still_saves():
    work_dir = _new_work_dir("copymode")
    session, good_bytes = _saved_session(work_dir)
    session.data["cycles"].append({"cycle_number": 2})
    with mock.patch("shutil.copymode", side_effect=OSError(1, "no")):
        session.save()
    assert_equal(len(AgentSession(session_dir=work_dir).data["cycles"]), 2)
    assert_equal(os.listdir(work_dir), ["agent_session.json"])


def test_save_when_rename_is_refused_once_still_saves():
    """Windows refuses the rename while another process has the file
    open: the rename is tried again."""
    work_dir = _new_work_dir("rename_refused_once")
    session, good_bytes = _saved_session(work_dir)
    session.data["cycles"].append({"cycle_number": 2})
    real_replace = os.replace
    calls = []
    def replace(source, target):
        calls.append(1)
        if len(calls) < 3:
            raise PermissionError(13, "in use")
        return real_replace(source, target)
    with mock.patch("os.replace", side_effect=replace):
        session.save()
    assert_equal(len(calls), 3)
    assert_equal(len(AgentSession(session_dir=work_dir).data["cycles"]), 2)
    assert_equal(os.listdir(work_dir), ["agent_session.json"])


def test_save_when_rename_stays_refused_keeps_previous_checkpoint():
    """The rename is refused every time: the session file is not written
    in place; the last complete file, with its R-free lock, is kept and
    no temporary file is left."""
    work_dir = _new_work_dir("rename_refused")
    session, good_bytes = _saved_session(work_dir)
    session.data["cycles"].append({"cycle_number": 2})
    written_in_place = []
    session._write_session_file_in_place = written_in_place.append
    refused = []
    def refuse(source, target):
        refused.append(target)
        raise PermissionError(13, "in use")
    printed = io.StringIO()
    with mock.patch("time.sleep") as sleep:
        with mock.patch("os.replace", side_effect=refuse):
            with contextlib.redirect_stdout(printed):
                session.save()
    assert_equal(written_in_place, [])
    assert_equal(len(refused), 5)
    # a wait between two tries, none after the last
    assert_equal(sleep.call_args_list, [mock.call(0.1)] * 4)
    assert_true("the previous file is kept" in printed.getvalue())
    assert_true(session.session_file in printed.getvalue())
    assert_equal(_read(session.session_file), good_bytes)
    reloaded = AgentSession(session_dir=work_dir)
    assert_equal(reloaded.data["rfree_mtz"], "/data/first_rfree.mtz")
    assert_equal(os.listdir(work_dir), ["agent_session.json"])
    # the next save, with the rename allowed, saves
    del session._write_session_file_in_place
    session.save()
    assert_equal(len(AgentSession(session_dir=work_dir).data["cycles"]), 2)


def test_no_temporary_file_then_short_write_keeps_previous_checkpoint():
    """No temporary file can be made and the write in place fails part
    way: the last complete session file is kept."""
    work_dir = _new_work_dir("no_temp_short_write")
    session, good_bytes = _saved_session(work_dir)
    session.data["cycles"].append({"cycle_number": 2})
    def short_write(f, text):
        f.write(text[:12])
        f.flush()
        raise OSError(28, "No space left on device")
    session._write_text = short_write
    real_fsync = os.fsync
    synced = []
    def fsync(fd):
        synced.append(os.fstat(fd).st_size)
        return real_fsync(fd)
    printed = io.StringIO()
    with mock.patch("tempfile.mkstemp", side_effect=PermissionError(13, "no")):
        with mock.patch("os.fsync", side_effect=fsync):
            with contextlib.redirect_stdout(printed):
                session.save()
    assert_equal(_read(session.session_file), good_bytes)
    assert_equal(len(AgentSession(session_dir=work_dir).data["cycles"]), 1)
    # the bytes written back were flushed, then synced to disk
    assert_equal(synced, [len(good_bytes)])
    # the failed save is reported
    assert_true("Could not save session file" in printed.getvalue())


def test_no_temporary_file_and_unreadable_checkpoint_reports_failure():
    """No temporary file can be made, the previous bytes cannot be read
    and the write in place fails: nothing can be written back; the
    failure is reported and save() returns."""
    work_dir = _new_work_dir("no_temp_unreadable")
    session, good_bytes = _saved_session(work_dir)
    session.data["cycles"].append({"cycle_number": 2})
    partial = []
    def short_write(f, text):
        partial.append(text[:12])
        f.write(text[:12])
        f.flush()
        raise OSError(28, "No space left on device")
    session._write_text = short_write
    real_open = open
    def open_but_not_for_reading(path, mode="r", *args, **kwargs):
        if mode == "rb":
            raise PermissionError(13, "cannot read")
        return real_open(path, mode, *args, **kwargs)
    printed = io.StringIO()
    with mock.patch("tempfile.mkstemp", side_effect=PermissionError(13, "no")):
        with mock.patch("builtins.open", side_effect=open_but_not_for_reading):
            with contextlib.redirect_stdout(printed):
                session.save()
    assert_true("Could not save session file" in printed.getvalue())
    assert_equal(len(partial), 1)
    # the short write is left as it is (a text-mode newline is the
    # platform's line ending on disk)
    assert_equal(_read(session.session_file),
      partial[0].replace("\n", os.linesep).encode("utf-8"))


def test_write_text_flushes_before_it_syncs():
    """_write_text: the text is written, flushed from Python's buffer and
    then synced to disk, in that order."""
    session = AgentSession(session_dir=_new_work_dir("write_text"))
    calls = []
    class Recorder(object):
        def write(self, text):
            calls.append(("write", text))
        def flush(self):
            calls.append(("flush",))
        def fileno(self):
            return 77
    with mock.patch("os.fsync",
                    side_effect=lambda fd: calls.append(("fsync", fd))):
        session._write_text(Recorder(), "text")
    assert_equal(calls, [("write", "text"), ("flush",), ("fsync", 77)])


def test_load_ignores_leftover_temporary_file():
    """A temporary file left by a killed process is not read as the session."""
    work_dir = _new_work_dir("leftover")
    session, good_bytes = _saved_session(work_dir)
    leftover = os.path.join(work_dir, ".agent_session.json.abc123.tmp")
    with open(leftover, "w", encoding="utf-8") as f:
        f.write('{"cycles": [{"cycle_number": 1}, {"cycle_num')
    reloaded = AgentSession(session_dir=work_dir)
    assert_equal(len(reloaded.data["cycles"]), 1)
    reloaded.data["cycles"].append({"cycle_number": 2})
    reloaded.save()
    assert_equal(len(AgentSession(session_dir=work_dir).data["cycles"]), 2)


# =============================================================================
# TEST RUNNER
# =============================================================================

def run_all_tests():
    """Run all tests with fail-fast behavior (cctbx style)."""
    run_tests_with_fail_fast()


if __name__ == "__main__":
    run_all_tests()
