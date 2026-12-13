"""
Lists of the files of a local PDB mirror, shared by the scripts of this
folder.
"""
import os
from libtbx.utils import Sorry

def get_path(name):
  """The folder the environment variable name points to."""
  path = os.getenv(name)
  if path is None:
    raise Sorry("Environment variable %s is not set."%name)
  if not os.path.isdir(path):
    raise Sorry("%s is not a folder: %s"%(name, path))
  return path

def get_model_files_dict(path):
  """
  PDB code -> model file, from the INDEX file of the mirror. The code is the
  file name without directories and extensions (ab/1abc.cif.gz -> 1abc).
  """
  result = {}
  with open(os.path.join(path, "INDEX"), "r") as ifn:
    for l in ifn.readlines():
      l = l.strip()
      if len(l) == 0: continue
      code = os.path.basename(l).split(".")[0].lower()
      result[code] = os.path.join(path, l)
  return result

def get_mtz_dict(path):
  """
  PDB code -> [MTZ file, its size], for the code.mtz files of the folder
  path, the smallest file first.
  """
  files = []
  with os.scandir(path) as entries:
    for entry in entries:
      if not entry.name.endswith(".mtz"): continue
      files.append((entry.stat().st_size, entry.name[:-4].lower(), entry.path))
  files.sort()
  result = {}
  for size, code, file_name in files:
    result[code] = [file_name, size]
  return result
