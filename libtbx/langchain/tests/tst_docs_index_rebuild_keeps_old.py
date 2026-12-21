#!/usr/bin/env python
"""
Tests that a failed rebuild of the documentation index keeps the old index.

run_build_db.run() builds the new index in a folder beside the existing
one and puts it in place of the existing one after the build is complete.
These tests replace the document loader, the embedding set-up and the
vector-store call with stand-ins (one test uses the real vector-store
step with chromadb, and is skipped without it): no network and no API
key are used.

All folders are made under tst_docs_index_rebuild_keeps_old_work in the
current folder; that folder is removed at the end.

Run with: libtbx.python tests/tst_docs_index_rebuild_keeps_old.py
"""

import contextlib
import io
import os
import shutil
import sys
import time

# Add parent directory to path for imports
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import run_build_db
from rag import vector_store

WORK = "tst_docs_index_rebuild_keeps_old_work"
OLD_INDEX_TEXT = "previous good index\n"
OLD_MANIFEST_TEXT = '{"old.html": {"mtime": 1.0, "size": 2}}\n'
NEW_INDEX_TEXT = "new index\n"
OTHER_INDEX_TEXT = "another index, not made by a rebuild\n"
MARKER = ".rebuild_marker"  # the default marker_suffix of run_build_db.run


class _Doc(object):
  """Stand-in for a langchain Document."""
  def __init__(self, source, text):
    self.metadata = {"source": source}
    self.page_content = text


class _Stand_ins(object):
  """Replace the loader, chunker, embedding set-up and vector-store call
  of run_build_db with local stand-ins; restore() puts the originals back.
  """
  names = ("load_all_docs_from_folder", "_custom_chunker",
    "get_llm_and_embeddings", "verify_embeddings", "create_and_persist_db")

  def __init__(self, n_docs=2, persist="ok", loader_raises=False,
      llm_raises=False):
    self.saved = dict((n, getattr(run_build_db, n)) for n in self.names)
    self.saved_rename = os.rename
    self.persist_dirs = []
    self.persist_keywords = []
    self.n_docs = n_docs
    self.persist = persist
    self.loader_raises = loader_raises
    self.llm_raises = llm_raises
    run_build_db.load_all_docs_from_folder = self.loader
    run_build_db._custom_chunker = lambda docs: list(docs)
    run_build_db.get_llm_and_embeddings = self.get_llm
    run_build_db.verify_embeddings = lambda *a, **k: None
    run_build_db.create_and_persist_db = self.create

  def restore(self):
    for n in self.names:
      setattr(run_build_db, n, self.saved[n])
    os.rename = self.saved_rename

  def loader(self, folder, excluded_dirs=None):
    if self.loader_raises:
      raise OSError("stand-in: documentation folder unreadable")
    docs = [_Doc("doc_%d.html" % i, "text %d" % i)
      for i in range(self.n_docs)]
    return docs, [d.metadata["source"] for d in docs]

  def get_llm(self, provider=None, timeout=None):
    if self.llm_raises:
      raise ValueError("stand-in: API key not set")
    return None, object()

  def create(self, docs, embeddings, db_dir, **kw):
    self.persist_dirs.append(db_dir)
    self.persist_keywords.append(kw)
    if self.persist == "missing":  # reports success, makes no folder
      return object()
    os.makedirs(db_dir)
    if self.persist == "empty":  # reports success, writes no file
      return object()
    _write(os.path.join(db_dir, "chroma.sqlite3"), NEW_INDEX_TEXT)
    if self.persist == "raise":  # fails after writing part of the index
      raise RuntimeError("stand-in: embedding call failed")
    if self.persist == "none":  # as vector_store does on a quota refusal
      return None
    return object()


def _make_old_index(name):
  """Make WORK/<name> holding an old index file and its manifest."""
  db_dir = os.path.join(WORK, name)
  os.makedirs(db_dir)
  _write(os.path.join(db_dir, "chroma.sqlite3"), OLD_INDEX_TEXT)
  _write(os.path.join(db_dir, "manifest_test.json"), OLD_MANIFEST_TEXT)
  return db_dir


def _write(path, text):
  with open(path, "w", encoding="utf-8") as f:
    f.write(text)


def _make_side_folder(db_dir, suffix, text, marked):
  """Make the folder db_dir + suffix holding an index file with text,
  with or without the marker file beside it."""
  os.makedirs(db_dir + suffix)
  _write(os.path.join(db_dir + suffix, "chroma.sqlite3"), text)
  if marked:
    _write(db_dir + suffix + MARKER, "marker\n")


def _resolved(db_dir):
  """db_dir with its parent folder resolved, as run_build_db names it."""
  return os.path.join(os.path.realpath(os.path.dirname(db_dir)),
    os.path.basename(db_dir))


def _read(path):
  if not os.path.isfile(path):
    return None
  with open(path, encoding="utf-8") as f:
    return f.read()


def _state(db_dir):
  """What is on disk: index text, manifest text, and the names beside
  the live folder that start with its name (side folders and their
  marker files)."""
  return {
    "index": _read(os.path.join(db_dir, "chroma.sqlite3")),
    "manifest": _read(os.path.join(db_dir, "manifest_test.json")),
    "side_folders": sorted(n for n in os.listdir(os.path.dirname(db_dir))
      if n.startswith(os.path.basename(db_dir)) and
        n != os.path.basename(db_dir)),
  }


OLD_STATE = {"index": OLD_INDEX_TEXT, "manifest": OLD_MANIFEST_TEXT,
  "side_folders": []}
NEW_STATE = {"index": NEW_INDEX_TEXT, "manifest": None, "side_folders": []}


def _run(db_dir, **kw):
  """Run the rebuild as phenix.rebuild_ai_database does: the manifest is
  written when run() returns a value that is not None.  Returns
  (result, exception)."""
  result, error = None, None
  try:
    result = run_build_db.run(docs_folder_path_list=["docs_stand_in"],
      db_dir=db_dir, provider="test", **kw)
  except Exception as e:
    error = e
  if result is not None:
    _write(os.path.join(db_dir, "manifest_test.json"), "new manifest\n")
  return result, error


def _check_old_kept(db_dir, label):
  state = _state(db_dir)
  assert state == OLD_STATE, (
    "%s: the old index, its manifest and nothing else should be there; "
    "expected %s, found %s" % (label, OLD_STATE, state))
  names = sorted(os.listdir(db_dir))
  assert names == ["chroma.sqlite3", "manifest_test.json"], (
    "%s: the old index folder should hold its two files and no marker "
    "file; found %s" % (label, names))


def test_persist_raises_keeps_old_index():
  """The embedding / vector-store step raises after writing part of the
  new index."""
  print("Test: persist_raises_keeps_old_index")
  db_dir = _make_old_index("db_raise")
  s = _Stand_ins(persist="raise")
  try:
    result, error = _run(db_dir)
  finally:
    s.restore()
  assert isinstance(error, RuntimeError) and "embedding call failed" in \
    str(error), "the failure should reach the caller; got result %r, " \
    "exception %r" % (result, error)
  _check_old_kept(db_dir, "vector-store step raised")
  print("  PASSED")


def test_persist_returns_none_keeps_old_index():
  """The vector-store function returns None (its answer to a quota
  refusal): run() returns None, so that no manifest is written."""
  print("Test: persist_returns_none_keeps_old_index")
  db_dir = _make_old_index("db_none")
  s = _Stand_ins(persist="none")
  try:
    result, error = _run(db_dir)
  finally:
    s.restore()
  assert result is None and error is None, (
    "run() should return None without an exception when the vector-store "
    "step returns None; got result %r, exception %r" % (result, error))
  _check_old_kept(db_dir, "vector-store step returned None")
  print("  PASSED")


def test_persist_writes_nothing_keeps_old_index():
  """The vector-store function returns an object but the new folder is
  missing or empty: not a complete index."""
  print("Test: persist_writes_nothing_keeps_old_index")
  for persist in ("empty", "missing"):
    db_dir = _make_old_index("db_nothing_" + persist)
    s = _Stand_ins(persist=persist)
    try:
      result, error = _run(db_dir)
    finally:
      s.restore()
    assert result is None and error is None, (
      "run() should return None when no index files were written (new "
      "folder %s); got result %r, exception %r" % (persist, result, error))
    _check_old_kept(db_dir, "vector-store step wrote nothing (%s)" % persist)
  print("  PASSED")


def test_empty_input_keeps_old_index():
  """No documents: nothing is built and the old index stays."""
  print("Test: empty_input_keeps_old_index")
  db_dir = _make_old_index("db_empty_input")
  s = _Stand_ins(n_docs=0)
  try:
    result, error = _run(db_dir)
  finally:
    s.restore()
  assert result is None and error is None, (
    "run() should return None for empty input; got result %r, "
    "exception %r" % (result, error))
  assert s.persist_dirs == [], (
    "the vector-store step should not be called for empty input; it was "
    "called with %s" % s.persist_dirs)
  _check_old_kept(db_dir, "empty input")
  print("  PASSED")


def test_loader_raises_keeps_old_index():
  """The documentation folder cannot be read."""
  print("Test: loader_raises_keeps_old_index")
  db_dir = _make_old_index("db_loader")
  s = _Stand_ins(loader_raises=True)
  try:
    result, error = _run(db_dir)
  finally:
    s.restore()
  assert isinstance(error, OSError), (
    "the loader's exception should reach the caller; got result %r, "
    "exception %r" % (result, error))
  _check_old_kept(db_dir, "loader raised")
  print("  PASSED")


def test_llm_setup_fails_keeps_old_index():
  """The embedding set-up fails (for example a missing API key)."""
  print("Test: llm_setup_fails_keeps_old_index")
  db_dir = _make_old_index("db_llm")
  s = _Stand_ins(llm_raises=True)
  try:
    result, error = _run(db_dir)
  finally:
    s.restore()
  assert isinstance(error, ValueError) and "unable to set up LLM" in \
    str(error), "the set-up failure should reach the caller; got result " \
    "%r, exception %r" % (result, error)
  _check_old_kept(db_dir, "embedding set-up failed")
  print("  PASSED")


def test_success_replaces_old_index():
  """A complete build replaces the old index; the build was made in the
  folder beside it, and the caller writes the manifest."""
  print("Test: success_replaces_old_index")
  db_dir = _make_old_index("db_ok")
  s = _Stand_ins()
  try:
    result, error = _run(db_dir)
  finally:
    s.restore()
  assert error is None and result == ["doc_0.html", "doc_1.html"], (
    "run() should return the list of processed files; got result %r, "
    "exception %r" % (result, error))
  assert s.persist_dirs == [_resolved(db_dir) + "_new"], (
    "the new index should be built in %s, not in the live folder; the "
    "vector-store step was given %s"
    % (_resolved(db_dir) + "_new", s.persist_dirs))
  assert s.persist_keywords == [{"close_client": True}], (
    "the vector-store step should be asked to close its client; it was "
    "called with the keywords %s" % s.persist_keywords)
  state = _state(db_dir)
  expected = dict(NEW_STATE, manifest="new manifest\n")
  assert state == expected, (
    "after a complete build the live folder should hold the new index "
    "and the new manifest and no side folder should be left; expected "
    "%s, found %s" % (expected, state))
  names = sorted(os.listdir(db_dir))
  assert names == ["chroma.sqlite3", "manifest_test.json"], (
    "the installed index should hold the index file and the manifest and "
    "no marker file; found %s" % names)
  print("  PASSED")


def test_success_without_old_index():
  """First build: there is no old index; a trailing separator on the
  folder name is accepted."""
  print("Test: success_without_old_index")
  db_dir = os.path.join(WORK, "db_first")
  s = _Stand_ins()
  try:
    result, error = _run(db_dir + os.sep)
  finally:
    s.restore()
  assert error is None and result == ["doc_0.html", "doc_1.html"], (
    "the first build should succeed; got result %r, exception %r"
    % (result, error))
  state = _state(db_dir)
  expected = dict(NEW_STATE, manifest="new manifest\n")
  assert state == expected, (
    "first build: expected %s, found %s" % (expected, state))
  print("  PASSED")


def test_suffix_parameters_are_used():
  """The names of the two side folders are parameters."""
  print("Test: suffix_parameters_are_used")
  db_dir = _make_old_index("db_suffix")
  s = _Stand_ins()
  seen = []
  def rename(src, dst):
    seen.append((src, dst))
    return s.saved_rename(src, dst)
  os.rename = rename
  try:
    result, error = _run(db_dir, new_suffix=".building",
      old_suffix=".previous")
  finally:
    s.restore()
  assert error is None and result is not None, (
    "the build should succeed; got result %r, exception %r"
    % (result, error))
  full = _resolved(db_dir)
  assert s.persist_dirs == [full + ".building"], (
    "new_suffix should name the build folder; the vector-store step was "
    "given %s" % s.persist_dirs)
  expected = [(full, full + ".previous"), (full + ".building", full)]
  assert seen == expected, (
    "old_suffix should name the folder the old index is moved to; "
    "expected renames %s, found %s" % (expected, seen))
  print("  PASSED")


def test_leftover_build_folder_is_removed():
  """A build folder with its marker file, as an interrupted earlier run
  leaves it, does not end up in the new index."""
  print("Test: leftover_build_folder_is_removed")
  db_dir = _make_old_index("db_leftover")
  os.makedirs(db_dir + "_new")
  _write(os.path.join(db_dir + "_new", "stale_file"),
    "from an interrupted run\n")
  _write(db_dir + "_new" + MARKER, "marker\n")
  s = _Stand_ins()
  try:
    result, error = _run(db_dir)
  finally:
    s.restore()
  assert error is None and result is not None, (
    "the build should succeed; got result %r, exception %r"
    % (result, error))
  names = sorted(os.listdir(db_dir))
  assert names == ["chroma.sqlite3", "manifest_test.json"], (
    "the live folder should hold the new index and manifest and not the "
    "stale file; found %s" % names)
  state = _state(db_dir)
  expected = dict(NEW_STATE, manifest="new manifest\n")
  assert state == expected, (
    "the new index should be in place and the build folder gone; "
    "expected %s, found %s" % (expected, state))
  print("  PASSED")


def test_replacement_fails_old_index_put_back():
  """Moving the new index into place fails after the old index was moved
  aside: the old index is moved back and the failure reaches the caller.
  """
  print("Test: replacement_fails_old_index_put_back")
  db_dir = _make_old_index("db_swap")
  s = _Stand_ins()
  def rename(src, dst):
    if src.endswith("_new"):
      raise OSError("stand-in: cannot move the new index into place")
    return s.saved_rename(src, dst)
  os.rename = rename
  try:
    result, error = _run(db_dir)
  finally:
    s.restore()
  assert isinstance(error, OSError) and "cannot move the new index" in \
    str(error), "the failure should reach the caller; got result %r, " \
    "exception %r" % (result, error)
  _check_old_kept(db_dir, "replacement failed")
  print("  PASSED")


def test_interrupted_replacement_is_recovered_by_next_run():
  """Neither the new index nor the old one can be moved to the live name:
  the old index stays in the side folder, and the next run, even one that
  fails, moves it back first."""
  print("Test: interrupted_replacement_is_recovered_by_next_run")
  db_dir = _make_old_index("db_recover")
  s = _Stand_ins()
  def rename(src, dst):
    if dst == _resolved(db_dir):
      raise OSError("stand-in: live name cannot be written")
    return s.saved_rename(src, dst)
  os.rename = rename
  try:
    result, error = _run(db_dir)
  finally:
    s.restore()
  assert isinstance(error, OSError), (
    "the failure should reach the caller; got result %r, exception %r"
    % (result, error))
  kept = _read(os.path.join(db_dir + "_old", "chroma.sqlite3"))
  assert not os.path.exists(db_dir) and kept == OLD_INDEX_TEXT, (
    "the old index should be in %s; live folder exists: %s, index text "
    "there: %r" % (db_dir + "_old", os.path.exists(db_dir), kept))
  assert not os.path.exists(db_dir + "_new"), (
    "the build folder %s should have been removed" % (db_dir + "_new"))
  assert os.path.isfile(db_dir + "_old" + MARKER), (
    "the marker file %s should be beside the old index"
    % (db_dir + "_old" + MARKER))
  s = _Stand_ins(persist="raise")
  try:
    result, error = _run(db_dir)
  finally:
    s.restore()
  assert isinstance(error, RuntimeError), (
    "the second run should fail in the vector-store step; got result "
    "%r, exception %r" % (result, error))
  _check_old_kept(db_dir, "run after an interrupted replacement")
  print("  PASSED")


def test_old_copy_not_removable_new_index_in_place():
  """The old copy cannot be removed after the replacement: the new index
  is in place and the run still returns the file list."""
  print("Test: old_copy_not_removable_new_index_in_place")
  db_dir = _make_old_index("db_cleanup")
  s = _Stand_ins()
  saved_rmtree = shutil.rmtree
  def rmtree(path, *a, **k):
    if path.endswith("_old"):
      raise OSError("stand-in: a file of the old index is in use")
    return saved_rmtree(path, *a, **k)
  shutil.rmtree = rmtree
  try:
    result, error = _run(db_dir)
  finally:
    shutil.rmtree = saved_rmtree
    s.restore()
  assert error is None and result is not None, (
    "the run should succeed; got result %r, exception %r"
    % (result, error))
  state = _state(db_dir)
  expected = {"index": NEW_INDEX_TEXT, "manifest": "new manifest\n",
    "side_folders": ["db_cleanup_old", "db_cleanup_old" + MARKER]}
  assert state == expected, (
    "expected the new index in place and the old copy and its marker "
    "file left beside it: "
    "%s, found %s" % (expected, state))
  print("  PASSED")


def test_stale_old_copy_is_removed():
  """An old copy with its marker file beside a live index (as left when
  it could not be removed) does not stop the next replacement; here it
  can be removed and is."""
  print("Test: stale_old_copy_is_removed")
  db_dir = _make_old_index("db_stale_old")
  _make_side_folder(db_dir, "_old", "index before the previous one\n", True)
  s = _Stand_ins()
  try:
    result, error = _run(db_dir)
  finally:
    s.restore()
  state = _state(db_dir)
  expected = dict(NEW_STATE, manifest="new manifest\n")
  assert error is None and state == expected, (
    "the new index should be in place and no side folder left; expected "
    "%s, found %s, exception %r" % (expected, state, error))
  print("  PASSED")


def test_without_db_dir():
  """Without db_dir there is no folder to protect: the vector-store step
  is called with None, and its None gives None from run()."""
  print("Test: without_db_dir")
  for persist, expected in (("none_no_dir", None),
      ("ok_no_dir", ["doc_0.html", "doc_1.html"])):
    s = _Stand_ins()
    calls = []
    def create(docs, embeddings, db_dir, close_client=None,
        persist=persist, calls=calls):
      calls.append(db_dir if close_client is True else
        "close_client=%r" % close_client)
      return None if persist == "none_no_dir" else object()
    run_build_db.create_and_persist_db = create
    try:
      result = run_build_db.run(docs_folder_path_list=["docs_stand_in"],
        db_dir=None, provider="test")
    finally:
      s.restore()
    assert calls == [None] and result == expected, (
      "without db_dir (%s): expected one vector-store call with None and "
      "result %r; found calls %s, result %r"
      % (persist, expected, calls, result))
  print("  PASSED")


def test_suffixes_must_give_different_paths():
  """Suffixes that are empty, equal, equal but for case, hold a separator
  or make a marker file coincide with a folder are refused before
  anything is changed."""
  print("Test: suffixes_must_give_different_paths")
  cases = (
    ("empty_new", dict(new_suffix="")),
    ("empty_old", dict(old_suffix="")),
    ("empty_marker", dict(marker_suffix="")),
    ("equal", dict(new_suffix="_stage", old_suffix="_stage")),
    ("equal_but_for_case", dict(new_suffix="_new", old_suffix="_NEW")),
    ("separator", dict(new_suffix=os.sep + "new")),
    # names that Windows takes as one
    ("period_at_end", dict(new_suffix="_stage", old_suffix="_stage.")),
    ("blank_at_end", dict(old_suffix="_old ")),
    ("marker_is_folder", dict(new_suffix="_a", marker_suffix="_b",
      old_suffix="_a_b")),
  )
  for name, kw in cases:
    db_dir = _make_old_index("db_suffix_" + name)
    s = _Stand_ins(persist="none")
    loads = []
    real_loader = s.loader
    def loader(folder, excluded_dirs=None, loads=loads,
        real_loader=real_loader):
      loads.append(folder)
      return real_loader(folder, excluded_dirs=excluded_dirs)
    run_build_db.load_all_docs_from_folder = loader
    try:
      result, error = _run(db_dir, **kw)
    finally:
      s.restore()
    assert isinstance(error, ValueError) and "paths that differ" in \
      str(error), "%s: %s should be refused with a ValueError; got " \
      "result %r, exception %r" % (name, kw, result, error)
    assert loads == [] and s.persist_dirs == [], (
      "%s: nothing should be loaded or built; loader calls %s, "
      "vector-store calls %s" % (name, loads, s.persist_dirs))
    _check_old_kept(db_dir, "suffixes refused (%s)" % name)
  print("  PASSED")


def test_side_folder_without_marker_is_not_touched():
  """A folder with the name of a side folder but no marker file is not
  removed, replaced or moved: the run stops before anything is loaded."""
  print("Test: side_folder_without_marker_is_not_touched")
  for name, suffix, live in (("new", "_new", True), ("old", "_old", True),
      ("old_no_live", "_old", False)):
    db_dir = os.path.join(WORK, "db_unmarked_" + name)
    if live:
      _make_old_index("db_unmarked_" + name)
    _make_side_folder(db_dir, suffix, OTHER_INDEX_TEXT, False)
    s = _Stand_ins()
    try:
      result, error = _run(db_dir)
    finally:
      s.restore()
    assert isinstance(error, RuntimeError) and (db_dir + suffix) in \
      str(error) and "no marker file" in str(error), (
      "%s: the run should stop with a RuntimeError naming %s; got result "
      "%r, exception %r" % (name, db_dir + suffix, result, error))
    assert s.persist_dirs == [], (
      "%s: the vector-store step should not be called; it was called "
      "with %s" % (name, s.persist_dirs))
    found = (_read(os.path.join(db_dir + suffix, "chroma.sqlite3")),
      _read(os.path.join(db_dir, "chroma.sqlite3")),
      sorted(os.listdir(db_dir + suffix)))
    expected = (OTHER_INDEX_TEXT, OLD_INDEX_TEXT if live else None,
      ["chroma.sqlite3"])
    assert found == expected, (
      "%s: the other folder and the live index should be as they were; "
      "expected (other index, live index, files in other folder) %s, "
      "found %s" % (name, expected, found))
  print("  PASSED")


def test_failure_before_the_new_index_is_in_place_removes_build_folder():
  """After a complete build, a failure before the new index is in place
  (old copy not removable, live folder not movable, or no old index and
  the new one not movable) leaves no build folder and no marker file."""
  print("Test: failure_before_the_new_index_is_in_place_removes_build_folder")
  for name in ("stale_old_not_removable", "live_not_movable",
      "first_build_not_movable"):
    db_dir = os.path.join(WORK, "db_before_install_" + name)
    if name != "first_build_not_movable":
      _make_old_index("db_before_install_" + name)
    if name == "stale_old_not_removable":
      _make_side_folder(db_dir, "_old", "index before the previous\n", True)
    s = _Stand_ins()
    saved_rmtree = shutil.rmtree
    def rmtree(path, *a, **k):
      if name == "stale_old_not_removable" and path.endswith("_old"):
        raise OSError("stand-in: old copy cannot be removed")
      return saved_rmtree(path, *a, **k)
    def rename(src, dst):
      if name == "live_not_movable" and dst.endswith("_old"):
        raise OSError("stand-in: live folder cannot be moved")
      if name == "first_build_not_movable":
        raise OSError("stand-in: new folder cannot be moved")
      return s.saved_rename(src, dst)
    shutil.rmtree = rmtree
    os.rename = rename
    try:
      result, error = _run(db_dir)
    finally:
      shutil.rmtree = saved_rmtree
      s.restore()
    assert isinstance(error, OSError) and "stand-in" in str(error), (
      "%s: the failure should reach the caller; got result %r, exception "
      "%r" % (name, result, error))
    beside = sorted(n for n in os.listdir(WORK)
      if n.startswith(os.path.basename(db_dir)))
    expected = {
      "stale_old_not_removable": [os.path.basename(db_dir),
        os.path.basename(db_dir) + "_old",
        os.path.basename(db_dir) + "_old" + MARKER],
      "live_not_movable": [os.path.basename(db_dir)],
      "first_build_not_movable": [],
    }[name]
    assert beside == expected, (
      "%s: no build folder or marker file of it should be left; "
      "expected %s, found %s" % (name, expected, beside))
    if name != "first_build_not_movable":
      index = _read(os.path.join(db_dir, "chroma.sqlite3"))
      assert index == OLD_INDEX_TEXT, (
        "%s: the old index should be in place; found %r" % (name, index))
  print("  PASSED")


def test_path_through_link_and_parent_is_used_as_given():
  """db_dir = alias/../docs_db, where alias is a link to actual/child,
  means actual/docs_db: the index is put there."""
  print("Test: path_through_link_and_parent_is_used_as_given")
  top = os.path.join(WORK, "links")
  os.makedirs(os.path.join(top, "actual", "child"))
  try:
    os.symlink(os.path.join("actual", "child"), os.path.join(top, "alias"))
  except (OSError, NotImplementedError, AttributeError):
    print("  SKIPPED (no symbolic links here)")
    return
  db_dir = os.path.join(top, "alias", os.pardir, "docs_db")
  s = _Stand_ins()
  try:
    result, error = _run(db_dir)
  finally:
    s.restore()
  found = (_read(os.path.join(top, "actual", "docs_db", "chroma.sqlite3")),
    os.path.exists(os.path.join(top, "docs_db")), error)
  assert found == (NEW_INDEX_TEXT, False, None), (
    "the index should be in actual/docs_db and nothing at the collapsed "
    "path; found (index in actual/docs_db, collapsed path exists, "
    "exception) %r" % (found,))
  print("  PASSED")


def test_db_dir_must_end_in_a_folder_name():
  """db_dir ending in "." or "..", or being the root, is refused before
  anything is changed (the side folders would not be beside it)."""
  print("Test: db_dir_must_end_in_a_folder_name")
  db_dir = _make_old_index("db_dots")
  for given in (os.path.join(db_dir, os.curdir),
      os.path.join(db_dir, os.curdir) + os.sep,
      os.path.join(db_dir, "sub", os.pardir), os.sep):
    s = _Stand_ins()
    result, error = None, None
    try:
      result = run_build_db.run(docs_folder_path_list=["docs_stand_in"],
        db_dir=given, provider="test")
    except Exception as e:
      error = e
    finally:
      s.restore()
    assert isinstance(error, ValueError) and "folder name" in str(error), (
      "db_dir %r should be refused with a ValueError; got result %r, "
      "exception %r" % (given, result, error))
    assert s.persist_dirs == [], (
      "db_dir %r: the vector-store step should not be called; it was "
      "called with %s" % (given, s.persist_dirs))
    _check_old_kept(db_dir, "db_dir %r refused" % given)
  # a db_dir that is a file is refused too, and the file stays
  a_file = os.path.join(os.path.dirname(db_dir), "db_is_a_file.txt")
  with open(a_file, "w", encoding="utf-8") as f:
    f.write("notes\n")
  s = _Stand_ins()
  result, error = None, None
  try:
    result = run_build_db.run(docs_folder_path_list=["docs_stand_in"],
      db_dir=a_file, provider="test")
  except Exception as e:
    error = e
  finally:
    s.restore()
  assert isinstance(error, ValueError) and "not a folder" in str(error), (
    "db_dir that is a file should be refused with a ValueError; got "
    "result %r, exception %r" % (result, error))
  assert s.persist_dirs == [], s.persist_dirs
  with open(a_file, encoding="utf-8") as f:
    assert f.read() == "notes\n", "the file given as db_dir was changed"
  beside = [n for n in os.listdir(os.path.dirname(a_file))
            if n.startswith("db_is_a_file")]
  assert beside == ["db_is_a_file.txt"], beside
  os.remove(a_file)
  print("  PASSED")


def test_missing_parent_folder_is_made():
  """First build into a folder whose parent does not exist: the parent is
  made.  If the build then fails, the parent stays, empty."""
  print("Test: missing_parent_folder_is_made")
  for persist, expected in (("ok", ["docs_db"]), ("none", [])):
    parent = os.path.join(WORK, "fresh_parent_" + persist)
    db_dir = os.path.join(parent, "docs_db")
    s = _Stand_ins(persist=persist)
    try:
      result, error = _run(db_dir)
    finally:
      s.restore()
    found = sorted(os.listdir(parent)) if os.path.isdir(parent) else None
    assert error is None and found == expected and \
      (result is not None) == (persist == "ok"), (
      "missing parent, vector-store step %s: expected no exception and "
      "%s in the parent folder; got result %r, exception %r, parent "
      "folder holds %s" % (persist, expected, result, error, found))
  print("  PASSED")


def test_failed_clean_up_is_reported_and_old_index_kept():
  """The build fails and the clean-up of the build folder fails too
  (the folder, or its marker file, cannot be removed): a warning with the
  error is printed, the build's own failure is what the caller gets, the
  old index is as it was, and what could not be removed stays."""
  print("Test: failed_clean_up_is_reported_and_old_index_kept")
  for name in ("folder", "marker"):
    db_dir = _make_old_index("db_clean_up_" + name)
    base = os.path.basename(db_dir)
    s = _Stand_ins(persist="raise")
    saved_rmtree, saved_remove = shutil.rmtree, os.remove
    def rmtree(path, *a, **k):
      if name == "folder" and path.endswith("_new"):
        raise OSError("stand-in: build folder cannot be removed")
      return saved_rmtree(path, *a, **k)
    def remove(path):
      if name == "marker" and path.endswith("_new" + MARKER):
        raise OSError("stand-in: marker file cannot be removed")
      return saved_remove(path)
    shutil.rmtree, os.remove = rmtree, remove
    out = io.StringIO()
    try:
      with contextlib.redirect_stdout(out):
        result, error = _run(db_dir)
    finally:
      shutil.rmtree, os.remove = saved_rmtree, saved_remove
      s.restore()
    assert isinstance(error, RuntimeError) and "embedding call failed" in \
      str(error), "%s: the build's failure should reach the caller; got " \
      "result %r, exception %r" % (name, result, error)
    warning = "the clean-up of its build folder failed: stand-in: %s" % (
      "build folder cannot be removed" if name == "folder"
      else "marker file cannot be removed")
    assert warning in out.getvalue(), (
      "%s: the output should hold the warning %r; output: %r"
      % (name, warning, out.getvalue()))
    state = _state(db_dir)
    left = [base + "_new", base + "_new" + MARKER] if name == "folder" \
      else [base + "_new" + MARKER]
    expected = dict(OLD_STATE, side_folders=left)
    assert state == expected, (
      "%s: the old index should be as it was and %s left beside it; "
      "expected %s, found %s" % (name, left, expected, state))
  print("  PASSED")


def test_path_object_is_accepted():
  """db_dir given as a pathlib path."""
  print("Test: path_object_is_accepted")
  import pathlib
  db_dir = _make_old_index("db_path_object")
  s = _Stand_ins()
  try:
    result, error = _run(pathlib.Path(db_dir))
  finally:
    s.restore()
  state = _state(db_dir)
  expected = dict(NEW_STATE, manifest="new manifest\n")
  assert error is None and state == expected, (
    "a path object should work as the same string; expected %s, found "
    "%s, result %r, exception %r" % (expected, state, result, error))
  print("  PASSED")


def test_no_open_file_in_build_folder_when_it_is_moved():
  """With the real vector-store step and Chroma (stand-in embeddings):
  when the build folder is moved to the live name, or removed after a
  build that raised or was refused for quota, this process has no open
  file in it, at the latest after wait_limit seconds (chromadb lets go of
  the last files shortly after close() returns).  Skipped without
  chromadb, langchain_chroma or psutil.
  """
  print("Test: no_open_file_in_build_folder_when_it_is_moved")
  try:
    import psutil
    from langchain_core.documents import Document
    from libtbx.langchain.rag._chroma_resilience import ensure_chroma
    chromadb_mod, Chroma = ensure_chroma()
  except Exception as e:
    chromadb_mod = Chroma = None
    print("  (%s: %s)" % (type(e).__name__, e))
  if Chroma is None:
    print("  SKIPPED (chromadb, langchain_chroma or psutil not usable)")
    return

  class _Embeddings(object):
    fail = None
    def _vector(self, text):
      return [float(len(text) % 7), float(len(text) % 5), 1.0]
    def embed_documents(self, texts):
      if self.fail:
        raise RuntimeError(self.fail)
      return [self._vector(t) for t in texts]
    def embed_query(self, text):
      return self._vector(text)

  db_dir = os.path.join(WORK, "db_handles")
  s = _Stand_ins()
  docs = [Document(page_content="page %d of the documentation" % i,
    metadata={"source": "doc_%d.html" % i}) for i in range(3)]
  run_build_db.load_all_docs_from_folder = lambda folder, \
    excluded_dirs=None: (docs, [d.metadata["source"] for d in docs])
  run_build_db.get_llm_and_embeddings = lambda provider=None, \
    timeout=None: (None, _Embeddings())
  real_create = vector_store.create_and_persist_db
  run_build_db.create_and_persist_db = lambda docs, embeddings, folder, \
    **kw: real_create(docs, embeddings, folder, pause_between_batches=0.0,
    **kw)
  wait_limit = 2.0
  def held_open(folder):
    real = os.path.realpath(folder) + os.sep
    start = time.time()
    while True:
      held = sorted(os.path.basename(f.path)
        for f in psutil.Process().open_files()
        if os.path.realpath(f.path).startswith(real))
      if not held or time.time() - start > wait_limit:
        return held
      time.sleep(0.02)
  open_at_move = []
  open_at_removal = []
  def rename(src, dst):
    open_at_move.append((src, held_open(src)))
    return s.saved_rename(src, dst)
  saved_rmtree = shutil.rmtree
  def rmtree(path, *a, **k):
    if path.endswith("_new"):
      open_at_removal.append((path, held_open(path)))
    return saved_rmtree(path, *a, **k)
  os.rename = rename
  shutil.rmtree = rmtree
  try:
    for build in (1, 2):
      # the second build names the folder by a path through itself
      result, error = _run(db_dir if build == 1 else
        os.path.join(db_dir, os.pardir, os.path.basename(db_dir)))
      assert error is None and result is not None, (
        "build %d with the real vector-store step should succeed; got "
        "result %r, exception %r" % (build, result, error))
    # a build that raises in the vector-store step, then a quota refusal
    _Embeddings.fail = "connection reset by peer"
    result, error = _run(db_dir)
    assert isinstance(error, RuntimeError) and "Failed to add batch" in \
      str(error), "the embedding failure should reach the caller; got " \
      "result %r, exception %r" % (result, error)
    _Embeddings.fail = "429 You exceeded your current quota"
    result, error = _run(db_dir)
    assert result is None and error is None, (
      "a quota refusal should give None; got result %r, exception %r"
      % (result, error))
  finally:
    shutil.rmtree = saved_rmtree
    s.restore()
  full = _resolved(db_dir)
  assert open_at_removal == [(full + "_new", []), (full + "_new", [])], (
    "after each of the two failed builds the build folder should be "
    "removed with no file in it held open by this process; (folder, "
    "open files) at removal: %s" % open_at_removal)
  beside = sorted(n for n in os.listdir(WORK)
    if n.startswith("db_handles") and n != "db_handles")
  assert beside == [], (
    "nothing should be left beside the index; found %s" % beside)
  moves = [src for src, held in open_at_move]
  expected = [full + "_new", full, full + "_new"]
  assert moves == expected, (
    "expected the moves of %s; found %s" % (expected, moves))
  assert [held for src, held in open_at_move] == [[], [], []], (
    "no file in a folder should be held open by this process when the "
    "folder is moved; (folder, open files): %s" % open_at_move)
  files = sorted(os.listdir(db_dir))
  assert "chroma.sqlite3" in files and \
    not [n for n in files if n.endswith(MARKER)], (
    "the installed folder should hold chroma.sqlite3 and no marker file; "
    "found %s" % files)
  client = chromadb_mod.PersistentClient(path=db_dir)
  try:
    count = client.get_collection("docs").count()
  finally:
    client.close()
  assert count == len(docs), (
    "the installed index should be readable and hold %d records; found "
    "%r" % (len(docs), count))
  print("  PASSED")


def test_db_dir_through_the_live_folder():
  """db_dir = docs_db/../docs_db names the folder by a path through
  itself: a failed rebuild keeps the old index, and the retry replaces
  it; nothing is left beside it."""
  print("Test: db_dir_through_the_live_folder")
  db_dir = _make_old_index("db_through")
  through = os.path.join(db_dir, os.pardir, os.path.basename(db_dir))
  s = _Stand_ins(persist="raise")
  try:
    result, error = _run(through)
  finally:
    s.restore()
  assert isinstance(error, RuntimeError) and "embedding call failed" in \
    str(error), "the first run should fail in the vector-store step; " \
    "got result %r, exception %r" % (result, error)
  _check_old_kept(db_dir, "failed rebuild, db_dir through the live folder")
  s = _Stand_ins()
  try:
    result, error = _run(through)
  finally:
    s.restore()
  state = _state(db_dir)
  expected = dict(NEW_STATE, manifest="new manifest\n")
  assert error is None and state == expected, (
    "the retry should replace the index; expected %s, found %s, result "
    "%r, exception %r" % (expected, state, result, error))
  print("  PASSED")


def test_parent_through_a_link_and_other_spelling():
  """The parent of db_dir is a symbolic link: the folders are named from
  the resolved parent.  An old copy left by a run that named db_dir one
  way is moved back by a run that names it another way."""
  print("Test: parent_through_a_link_and_other_spelling")
  os.makedirs(os.path.join(WORK, "real_parent"))
  try:
    os.symlink("real_parent", os.path.join(WORK, "link_parent"))
  except (OSError, NotImplementedError, AttributeError):
    print("  SKIPPED (no symbolic links here)")
    return
  db_dir = _make_old_index(os.path.join("real_parent", "docs_db"))
  linked = os.path.join(WORK, "link_parent", "docs_db")
  full = _resolved(db_dir)
  s = _Stand_ins()
  def rename(src, dst):
    if dst == full:
      raise OSError("stand-in: live name cannot be written")
    return s.saved_rename(src, dst)
  os.rename = rename
  try:
    result, error = _run(linked)
  finally:
    s.restore()
  kept = _read(os.path.join(db_dir + "_old", "chroma.sqlite3"))
  assert isinstance(error, OSError) and kept == OLD_INDEX_TEXT and \
    s.persist_dirs == [full + "_new"], (
    "the run through the link should build in %s and leave the old "
    "index in %s; vector-store calls %s, index text there %r, "
    "exception %r" % (full + "_new", db_dir + "_old", s.persist_dirs,
    kept, error))
  s = _Stand_ins(persist="none")
  try:
    result, error = _run(os.path.abspath(db_dir))
  finally:
    s.restore()
  assert result is None and error is None, (
    "the second run should return None; got result %r, exception %r"
    % (result, error))
  _check_old_kept(db_dir, "old copy moved back by a run with another "
    "spelling of db_dir")
  print("  PASSED")


def test_db_dir_is_a_link():
  """db_dir itself is a symbolic link: the folder it points to is
  replaced, the link stays, nothing is left beside either, and a second
  rebuild runs."""
  print("Test: db_dir_is_a_link")
  real = _make_old_index(os.path.join("link_target", "real_db"))
  os.makedirs(os.path.join(WORK, "link_home"))
  linked = os.path.join(WORK, "link_home", "docs_db")
  try:
    os.symlink(os.path.join(os.pardir, "link_target", "real_db"), linked)
  except (OSError, NotImplementedError, AttributeError):
    print("  SKIPPED (no symbolic links here)")
    return
  full = os.path.realpath(real)
  for turn in (1, 2):
    s = _Stand_ins()
    try:
      result, error = _run(linked)
    finally:
      s.restore()
    assert error is None and result == ["doc_0.html", "doc_1.html"], (
      "run %d through the link: got result %r, exception %r"
      % (turn, result, error))
    assert s.persist_dirs == [full + "_new"], (
      "run %d: the new index should be built beside the real folder, "
      "in %s; the vector-store step was given %s"
      % (turn, full + "_new", s.persist_dirs))
    assert os.path.islink(linked), "run %d: the link was replaced" % turn
    expected = dict(NEW_STATE, manifest="new manifest\n")
    assert _state(real) == expected, (
      "run %d: expected %s in the real folder, found %s"
      % (turn, expected, _state(real)))
    names = sorted(os.listdir(os.path.dirname(linked)))
    assert names == ["docs_db"], (
      "run %d: nothing should be left beside the link; found %s"
      % (turn, names))
  print("  PASSED")


def test_vector_store_step_closes_its_client():
  """create_and_persist_db and the database client it made.  Without
  close_client the client stays open when a store is returned (the store
  can be used) and is closed when None is returned (quota refusal) or an
  exception is raised.  With close_client=True it is closed in all three
  cases.  A client without close() (as of an older chromadb) is left
  alone.  Stand-ins for chromadb and the store class: no database."""
  print("Test: vector_store_step_closes_its_client")
  from langchain_core.documents import Document
  events = []
  class _Client(object):
    def close(self):
      events.append("closed")
  class _Client_without_close(object):
    pass
  class _Store(object):
    fail = None
    def __init__(self, client, collection_name, embedding_function):
      events.append("store made")
    def add_documents(self, batch):
      if self.fail:
        raise RuntimeError(self.fail)
      events.append("added %d" % len(batch))
  class _Chromadb(object):
    client_class = _Client
    @classmethod
    def PersistentClient(cls, path):
      events.append("client for %s" % path)
      return cls.client_class()
  docs = [Document(page_content="text", metadata={"source": "a.html"})]
  made = ["client for db", "store made"]
  quota = "you exceeded your current quota"
  saved = vector_store.ensure_chroma
  vector_store.ensure_chroma = lambda: (_Chromadb, _Store)
  try:
    for label, kw, fail, client_class, expected_events, expected_result in (
        ("default, success", {}, None, _Client,
          made + ["added 1"], "store"),
        ("default, quota refusal", {}, quota, _Client,
          made + ["closed"], None),
        ("default, exception", {}, "disk full", _Client,
          made + ["closed"], "RuntimeError"),
        ("close_client=False, success", {"close_client": False}, None,
          _Client, made + ["added 1"], "store"),
        ("close_client=True, success", {"close_client": True}, None,
          _Client, made + ["added 1", "closed"], "store"),
        ("close_client=True, quota refusal", {"close_client": True}, quota,
          _Client, made + ["closed"], None),
        ("close_client=True, exception", {"close_client": True},
          "disk full", _Client, made + ["closed"], "RuntimeError"),
        ("close_client=True, client without close()",
          {"close_client": True}, None, _Client_without_close,
          made + ["added 1"], "store"),
        ("default, exception, client without close()", {}, "disk full",
          _Client_without_close, made, "RuntimeError")):
      del events[:]
      _Store.fail = fail
      _Chromadb.client_class = client_class
      try:
        result = vector_store.create_and_persist_db(docs, None, "db",
          pause_between_batches=0.0, **kw)
        if isinstance(result, _Store):
          if not kw.get("close_client"):
            # the returned store can be used: its client was not closed
            result.add_documents(docs)
            assert events[-1] == "added 1" and "closed" not in events, (
              "%s: the returned store should be usable and its client "
              "open; calls: %s" % (label, events))
            del events[-1]
          result = "store"
      except RuntimeError as e:
        result = "RuntimeError" if "Failed to add batch" in str(e) else e
      assert (events, result) == (expected_events, expected_result), (
        "%s: expected the calls %s and the result %r; found %s and %r"
        % (label, expected_events, expected_result, events, result))
  finally:
    vector_store.ensure_chroma = saved
  print("  PASSED")


def run_all_tests():
  """Run all tests."""
  print("=" * 60)
  print("DOCS INDEX REBUILD TESTS")
  print("run_build_db loaded from: %s" % run_build_db.__file__)
  print("vector_store loaded from: %s" % vector_store.__file__)
  print("=" * 60)
  assert not os.path.exists(WORK), (
    "%s exists in the current folder; remove it first" % WORK)
  os.makedirs(WORK)
  try:
    test_persist_raises_keeps_old_index()
    test_persist_returns_none_keeps_old_index()
    test_persist_writes_nothing_keeps_old_index()
    test_empty_input_keeps_old_index()
    test_loader_raises_keeps_old_index()
    test_llm_setup_fails_keeps_old_index()
    test_success_replaces_old_index()
    test_success_without_old_index()
    test_suffix_parameters_are_used()
    test_leftover_build_folder_is_removed()
    test_replacement_fails_old_index_put_back()
    test_interrupted_replacement_is_recovered_by_next_run()
    test_old_copy_not_removable_new_index_in_place()
    test_stale_old_copy_is_removed()
    test_without_db_dir()
    test_suffixes_must_give_different_paths()
    test_side_folder_without_marker_is_not_touched()
    test_failure_before_the_new_index_is_in_place_removes_build_folder()
    test_path_through_link_and_parent_is_used_as_given()
    test_db_dir_must_end_in_a_folder_name()
    test_missing_parent_folder_is_made()
    test_failed_clean_up_is_reported_and_old_index_kept()
    test_path_object_is_accepted()
    test_no_open_file_in_build_folder_when_it_is_moved()
    test_db_dir_through_the_live_folder()
    test_parent_through_a_link_and_other_spelling()
    test_db_dir_is_a_link()
    test_vector_store_step_closes_its_client()
  finally:
    shutil.rmtree(WORK)
  print("=" * 60)
  print("ALL DOCS INDEX REBUILD TESTS PASSED")
  print("=" * 60)
  return True


if __name__ == "__main__":
  run_all_tests()
