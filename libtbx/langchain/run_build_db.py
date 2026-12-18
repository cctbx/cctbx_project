"""
Script to build and persist the documentation vector database.
"""
from __future__ import division
import os
import shutil  # <--- Added for cleanup

from libtbx.langchain.core.llm import (
  get_llm_and_embeddings, verify_embeddings, default_model_for_provider)
# Import the chunker explicitly
from libtbx.langchain.rag.document_loader import (
  load_all_docs_from_folder, _custom_chunker)
from libtbx.langchain.rag.vector_store import create_and_persist_db

def run(docs_folder_path_list=["./data_docs/"], db_dir=None,
    excluded_dirs=None, provider=None, timeout=300,
    new_suffix="_new", old_suffix="_old", marker_suffix=".rebuild_marker"):
  """
  Build the documentation database from the documents in the folders.

  With db_dir, the database is built in the folder db_dir + new_suffix and
  is moved to db_dir after the build is complete.  If the build fails,
  the existing database is kept.  See _build_new_db_and_replace for the
  steps and for what can be left behind when a step of the replacement
  or of the clean-up fails.

  Each of the two side folders has a marker file beside it, named as the
  folder plus marker_suffix, written before the folder is made.  A side
  folder that exists without its marker file is not touched: run() raises
  before it changes anything.  If db_dir is missing and the side folder
  for the existing database is there with its marker file, that folder is
  moved to db_dir first, also in a run that fails later.

  The parent folder of db_dir is resolved once, at the start (symbolic
  links, ".."), and the folders and messages are named from the resolved
  parent.  If db_dir itself is a symbolic link, the folder it points to
  is the database: that folder is replaced, the side folders are made
  beside it, and the link stays.  Not handled: a folder name so long
  that the name plus the suffixes is over the name limit of the file
  system.

  Parameters
  ----------
  docs_folder_path_list : list of str
      Folders with the documents.
  db_dir : str or path object, optional
      The folder of the database.
  excluded_dirs : list of str, optional
      Names of sub-folders to skip.
  provider : str, optional
      The embedding provider; default from LLM_PROVIDER, else ollama.
  timeout : int
      Timeout for the embedding set-up, in seconds.
  new_suffix : str
      Added to db_dir to name the folder the new database is built in.
  old_suffix : str
      Added to db_dir to name the folder the existing database is kept in
      while the new one is moved into place.
  marker_suffix : str
      Added to the name of a side folder to name its marker file.

  Returns
  -------
  list of str or None
      The files processed, or None if no database was built (no documents,
      or the vector-store step did not produce a database).

  Raises
  ------
  ValueError
      If the embedding model cannot be set up, if db_dir does not end in
      a folder name or is something other than a folder, or if the
      suffixes are empty, contain a path separator, end in a period or a
      blank, or do not make db_dir and the four side paths all different
      (compared without regard to case).
  RuntimeError
      If a side folder exists without its marker file.

  Errors of the vector-store step and of the moves are passed on; the
  existing database is kept (see _build_new_db_and_replace).
  """

  if provider is None:
    provider = os.getenv("LLM_PROVIDER", "ollama")

  new_dir = old_dir = new_marker = old_marker = None
  if db_dir:
    separators = os.sep + (os.altsep or "")
    parent, name = os.path.split(os.fspath(db_dir).rstrip(separators))
    db_dir = os.path.join(os.path.realpath(parent), name)
    if name not in ("", os.curdir, os.pardir) and os.path.islink(db_dir):
      # The database is the folder the link points to: that one is
      # replaced, with the side folders beside it, and the link stays.
      db_dir = os.path.realpath(db_dir)
      name = os.path.basename(db_dir)
    new_dir = db_dir + new_suffix
    old_dir = db_dir + old_suffix
    new_marker = new_dir + marker_suffix
    old_marker = old_dir + marker_suffix
    suffixes = (new_suffix, old_suffix, marker_suffix)
    paths = (db_dir, new_dir, old_dir, new_marker, old_marker)
    if (name in ("", os.curdir, os.pardir)
        or any(c in x for x in suffixes for c in separators)
        # (Windows drops a period or a blank at the end of a name)
        or any(x[-1:] in (".", " ") for x in suffixes)
        or len(set(x.casefold() for x in paths)) != len(paths)):
      raise ValueError(
        "Sorry, db_dir must end in a folder name, and new_suffix %r, "
        "old_suffix %r and marker_suffix %r must be non-empty, without a "
        "path separator or a period or blank at the end, and give paths "
        "that differ without regard to case; they give %s. Nothing was "
        "changed." % (suffixes + (paths,)))
    if os.path.lexists(db_dir) and not os.path.isdir(db_dir):
      # (a file of that name would be moved aside like a database)
      raise ValueError(
        "Sorry, db_dir %s exists and is not a folder. Nothing was "
        "changed." % db_dir)
    for folder, marker in ((new_dir, new_marker), (old_dir, old_marker)):
      if os.path.lexists(folder) and not os.path.isfile(marker):
        raise RuntimeError(
          "Sorry, %s exists and has no marker file %s, so it cannot be "
          "verified that a rebuild of %s made it. The rebuild uses a "
          "folder of that name. Nothing was changed. Move or remove %s, "
          "or give another suffix, and run again."
          % (folder, marker, db_dir, folder))
    # A replacement that stopped between its two moves leaves the database
    # in old_dir with its marker file: move it back before anything else.
    if os.path.isdir(old_dir) and not os.path.exists(db_dir):
      print(f"Moving the database found at {old_dir} back to {db_dir}...")
      os.rename(old_dir, db_dir)
      os.remove(old_marker)

  if not docs_folder_path_list:
    docs_folder_path_list = ["./data_docs/"]

  all_processed_files = []
  raw_docs = []

  # 1. Create a set to track unique file paths
  seen_files = set()

  for docs_folder_path in docs_folder_path_list:
    new_docs, new_files = load_all_docs_from_folder(
      docs_folder_path,
      excluded_dirs=excluded_dirs
    )

    # 2. Filter out duplicates
    unique_new_docs = []
    for doc in new_docs:
      source = doc.metadata.get('source')
      # Only add if we haven't seen this file path before
      if source and source not in seen_files:
        unique_new_docs.append(doc)
        seen_files.add(source)
      elif not source:
         # Safety for docs without source metadata
         unique_new_docs.append(doc)

    raw_docs.extend(unique_new_docs)

    # Same for the file list
    for f in new_files:
      if f not in all_processed_files:
        all_processed_files.append(f)

  print(f"Total unique documents loaded: {len(raw_docs)}")

  # 2. CHUNKING: Apply your smart chunker logic here
  print(f"Chunking {len(raw_docs)} documents...")
  chunked_docs = _custom_chunker(raw_docs)
  print(f"Created {len(chunked_docs)} chunks.")

  if not chunked_docs:
    print("No documents to put in the database: no database is built.")
    return None

  try:
    llm, embeddings = get_llm_and_embeddings(
      provider=provider, timeout=timeout)
  except ValueError as e:
    print(e)
    raise ValueError("Sorry, unable to set up LLM with %s" % (provider))

  # Preflight the embedding model with one real call BEFORE building the
  # database.  Catches the silent-fallback failure where a wrong embedding
  # deployment name (notably on the portkey/Azure gateway) is routed to a chat
  # model (e.g. gpt-5-mini) instead of erroring -- which would otherwise build
  # a database of meaningless vectors.  Prints a LOUD warning but does NOT
  # abort (a stale expected-dimension table must never block a legitimate
  # build).  Placed here so EVERY caller (rebuild, update, ...) is covered.
  try:
    # Prefer the model name actually built into the embeddings object (LangChain
    # OpenAI/Ollama/Google embeddings all expose `.model`), so the check matches
    # what will really be used -- including any env override (e.g.
    # OLLAMA_EMBED_MODEL) that a re-derived default would miss.  Fall back to the
    # provider default only if the object does not expose it.
    _emodel = getattr(embeddings, "model", None) \
        or default_model_for_provider(provider, role="rag_embedding")
    verify_embeddings(embeddings, embedding_model_name=_emodel,
                      provider=provider, log=print)
  except Exception as _e:
    print("WARNING: embedding preflight could not run (%s: %s); continuing."
          % (type(_e).__name__, _e))

  # Pass the CHUNKED docs, not the raw docs
  if db_dir:
    built = _build_new_db_and_replace(chunked_docs, embeddings, db_dir,
      new_dir, old_dir, new_marker, old_marker)
  else:
    built = create_and_persist_db(chunked_docs, embeddings, db_dir,
      close_client=True) is not None
  if not built:
    print("The database was not built.")
    return None

  return all_processed_files

def _write_marker(marker, folder):
  """Write the marker file of a side folder."""
  with open(marker, "w", encoding="utf-8") as f:
    f.write("A rebuild by libtbx.langchain.run_build_db uses the folder "
      "%s and may remove it.\n" % folder)

def _remove_side_folder(folder, marker):
  """Remove a side folder, then its marker file."""
  if os.path.exists(folder):
    shutil.rmtree(folder)
  if os.path.isfile(marker):
    os.remove(marker)

def _build_new_db_and_replace(chunked_docs, embeddings, db_dir, new_dir,
    old_dir, new_marker, old_marker):
  """
  Build the database in new_dir and put it in place of db_dir.

  The steps: the existing database is moved to old_dir, the new one is
  moved to db_dir, then old_dir is removed.  For the time between the two
  moves there is no database at db_dir.

  If the build fails, db_dir is not touched.  If the new database cannot
  be moved to db_dir, a move of the existing one back to db_dir is tried;
  if that fails too, the existing database stays in old_dir with its
  marker file, and the next call of run() tries the move again.  If the
  new database was not put in place, removal of new_dir and of its marker
  file is tried; if that fails, a warning with the error is printed and
  what could not be removed stays.  The same holds for old_dir and its
  marker file after the replacement.

  create_and_persist_db is asked to close its database client before it
  returns; it also closes it before it raises.  That this process then
  has no open file in new_dir at the moment the folder is moved or
  removed is not guaranteed.

  Each marker file is written before its folder is made, and its removal
  is tried after the folder is gone; the marker files are beside the
  folders, not in them.  A missing parent folder of db_dir is made before
  the build and stays if the build fails.

  Parameters
  ----------
  chunked_docs : list
      The chunked documents to embed and store.
  embeddings : object
      The embedding model.
  db_dir : str
      The folder of the database in use.
  new_dir : str
      The folder to build in, on the same file system as db_dir.
  old_dir : str
      The folder the existing database is kept in during the replacement.
  new_marker : str
      The marker file of new_dir.
  old_marker : str
      The marker file of old_dir.

  Returns
  -------
  bool
      True if the new database is in place, False if the build did not
      produce a database.
  """
  _remove_side_folder(new_dir, new_marker)
  installed = False
  have_old = False
  try:
    os.makedirs(os.path.dirname(new_dir), exist_ok=True)
    _write_marker(new_marker, new_dir)
    built = create_and_persist_db(chunked_docs, embeddings, new_dir,
      close_client=True) is not None
    if (not built or not os.path.isdir(new_dir)
        or len(os.listdir(new_dir)) == 0):
      return False
    _remove_side_folder(old_dir, old_marker)
    have_old = os.path.exists(db_dir)
    if have_old:
      _write_marker(old_marker, old_dir)
      try:
        os.rename(db_dir, old_dir)
      except Exception:
        os.remove(old_marker)
        raise
    try:
      os.rename(new_dir, db_dir)
    except Exception:
      if have_old:
        print(f"Could not put the new database in place; the existing "
          f"database is in {old_dir}. Moving it back to {db_dir}...")
        os.rename(old_dir, db_dir)
        os.remove(old_marker)
        print("The existing database is back in place.")
      raise
    installed = True
    print(f"The new database is in place at {db_dir}.")
  finally:
    if not installed:
      try:
        _remove_side_folder(new_dir, new_marker)
      except OSError as e:
        print(f"WARNING: the rebuild did not finish, and the clean-up of "
          f"its build folder failed: {e}")
  try:
    os.remove(new_marker)
    if have_old:
      _remove_side_folder(old_dir, old_marker)
  except OSError as e:
    print(f"WARNING: the new database is in place at {db_dir}, but the "
      f"clean-up beside it failed: {e}")
  return True

if __name__ == "__main__":
  run()

