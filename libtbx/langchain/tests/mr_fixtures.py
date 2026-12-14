"""
Fixture files for the molecular-replacement tests (tst_mr_routing.py,
tst_command_builder.py).

The agent leaves a file whose path a command does not carry whole (a
space, a quote, a "+") out of a file list, and graph_nodes takes a path
with a "/scratch/" or "/temp" part for a program's temporary folder.
plain_tmpdir makes the fixture folder where neither happens, or says
that no such folder was found.
"""

from __future__ import absolute_import, division, print_function

import io
import os
import tempfile

# A model of 200 CA atoms (a model the agent takes for a protein chain).
ATOMS = "".join(
  "ATOM  %5d  CA  ALA A%4d    %8.3f%8.3f%8.3f  1.00 20.00           C\n"
  % (i, i, 3.8 * i % 50, 1.5 * i % 40, 2.0 * i % 30) for i in range(1, 201))

# Parts of a path that graph_nodes reads as a program's temporary folder
# (graph_nodes, temp_dir_markers).
TEMP_FOLDER_MARKERS = ("/TEMP", "/temp", "/scratch/")


def write_file(d, name):
  """
  Write a fixture file: ATOMS for a .pdb file, one line otherwise.

  Parameters
  ----------
  d : str
    The folder.
  name : str
    The file name.

  Returns
  -------
  str
    The file's path.
  """
  path = os.path.join(d, name)
  with io.open(path, "w", encoding="utf-8") as f:
    f.write(ATOMS if name.endswith(".pdb") else u"x\n")
  return path


def _is_plain(folder):
  try:
    from libtbx.langchain.agent.command_builder import read_whole_from_command
  except ImportError:
    from agent.command_builder import read_whole_from_command
  probe = os.path.join(folder, "x.pdb")
  return read_whole_from_command(probe) and not any(
    m in probe.replace("\\", "/") for m in TEMP_FOLDER_MARKERS)


def plain_tmpdir(prefix="tst_mr_"):
  """
  A new temporary folder whose path the agent reads whole.

  The first of these whose path is plain: the system temporary folder,
  the working folder, /tmp, the home folder.

  Parameters
  ----------
  prefix : str
    The start of the folder's name.

  Returns
  -------
  str
    The folder's path; the caller removes it.

  Raises
  ------
  RuntimeError
    If none of them has a plain path (set TMPDIR, or TEMP on Windows, to
    such a folder).
  """
  candidates = [tempfile.gettempdir(), os.getcwd(), "/tmp",
                os.path.expanduser("~")]
  for base in candidates:
    if os.path.isdir(base) and os.access(base, os.W_OK) and _is_plain(base):
      return tempfile.mkdtemp(prefix=prefix, dir=base)
  raise RuntimeError(
    "No folder for the test fixtures has a path the agent reads whole "
    "(tried %s); set TMPDIR (TEMP on Windows) to one without spaces, "
    "quotes, '+' or a /scratch/ or /temp part." % ", ".join(candidates))
