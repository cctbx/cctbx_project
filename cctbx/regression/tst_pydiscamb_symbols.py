import os
import re
import sys
from libtbx import easy_run

# On Linux the symbols of the cctbx extensions are global, and pydiscamb
# must not take them: neither the CIF parser of iotbx_cif_ext
# (cctbx.xray.structure_factors.misc imports pydiscamb accordingly) nor the
# OpenMP stubs of libomptbx (omptbx/stubs.h gives them names of their own).
# The dynamic linker reports where each symbol is bound.

def bindings_to(lines, library):
  """
  The bindings of the pydiscamb extension to a library.

  Parameters
  ----------
  lines : list of str
      Output of the dynamic linker with LD_DEBUG=bindings.
  library : str
      The start of the file name of the library.

  Returns
  -------
  n_bindings : int
      The number of bindings of the pydiscamb extension.
  to_library : list of str
      The lines that bind it to the library.
  """
  pattern = re.compile(r"binding file (\S+) \[\d+\] to (\S+) \[\d+\]:")
  n_bindings = 0
  to_library = []
  for line in lines:
    m = pattern.search(line)
    if m is None:
      continue
    if "_cpp_module" not in os.path.basename(m.group(1)):
      continue
    n_bindings += 1
    if os.path.basename(m.group(2)).startswith(library):
      to_library.append(line.strip())
  return n_bindings, to_library

def run():
  from cctbx.xray.structure_factors import pydiscamb_is_installed
  if not sys.platform.startswith("linux") or not pydiscamb_is_installed:
    print("Skipping: needs Linux and pydiscamb")
    return
  # pydiscamb as cctbx imports it, after the CIF parser of iotbx is loaded,
  # and imported directly, after an extension that uses libomptbx
  for imports, library in [
      ("import iotbx.cif", "iotbx_cif_ext"),
      ("import scitbx.fftpack; import pydiscamb", "libomptbx")]:
    result = easy_run.fully_buffered(
      'LD_DEBUG=bindings libtbx.python -c "%s" 2>&1 | grep _cpp_module'
      % imports)
    assert result.return_code == 0, result.return_code
    n_bindings, to_library = bindings_to(result.stdout_lines, library)
    assert n_bindings > 0
    assert len(to_library) == 0, "\n".join(to_library[:10])
  print("OK")

if __name__ == "__main__":
  run()
