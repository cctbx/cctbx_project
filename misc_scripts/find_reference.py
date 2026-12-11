"""
Utility script to process bulk (model,data) pairs
"""

from __future__ import absolute_import, division, print_function
import os, sys
from libtbx import easy_mp
import iotbx.cif
import traceback
import os
from iotbx import reflection_file_reader
from libtbx import easy_run
from pdb_mirror import get_model_files_dict, get_mtz_dict

cif_files = os.getenv('PDB_MIRROR_MMCIF')
pdbmtz = os.getenv('PDBMTZ')

def run_one(args):
  cif, hkl, code = args
  #
  try:
    miller_arrays = reflection_file_reader.any_reflection_file(file_name =
      hkl).as_miller_arrays()
    d_min = miller_arrays[0].d_min()
    if d_min < 3.0: return None
    if d_min > 4.5: return None
    cmd = "phenix.find_reference %s use_abs=true use_master=true include_models=csm output.prefix=%s --json >& %s.zlog"%(cif, code, code)
    easy_run.call(cmd)
  #
  except Exception as e:
    of = open("%s.log"%code, "w")
    traceback.print_exc(file=of)
    of.close()

def run(cmdargs, NPROC=128):
  #
  processed = []
  for f in os.listdir("."):
    if(f.endswith(".mtz")):
      processed.append(f[:f.index(".")])
  #
  cifs = get_model_files_dict(path=cif_files)
  hkls = get_mtz_dict(path=pdbmtz)
  print("Number of cifs:", len(cifs.keys()))
  print("Number of hkls:", len(hkls.keys()))
  argss = []
  for code in hkls.keys():
    if(code in processed): continue
    hkl,size = hkls[code]
    try:
      cif = cifs[code]
      argss.append([cif, hkl, code])
    except: pass # intentional
  print("NEW FILES TO PROCESS:", len(argss))
  if(NPROC>1):
    stdout_and_results = easy_mp.pool_map(
      processes    = NPROC,
      fixed_func   = run_one,
      args         = argss,
      func_wrapper = "buffer_stdout_stderr")
  else:
    for args in argss:
      run_one(args)

if (__name__ == "__main__"):
  run(sys.argv[1:])
