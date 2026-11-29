"""Check display=header of mmtbx.where_is_that_cif_file."""
import os
from io import StringIO

import libtbx.load_env

def run_where(args):
  """Run the program with the command-line argument handling.

  Parameters
  ----------
  args : list of str
    Command-line words.

  Returns
  -------
  tuple of (dict, str)
    The program results and the text written to its log.
  """
  # imported here: mmtbx.monomer_library.geostd_utils needs the phenix
  # module at import time, and a build without it must reach the skip
  from iotbx.cli_parser import run_program
  from mmtbx.programs.elbow_services import Program_where_is_that_cif_file
  from mmtbx.command_line.where_is_that_cif_file import custom_args_proc
  log = StringIO()
  results = run_program(program_class=Program_where_is_that_cif_file,
                        custom_process_arguments=custom_args_proc,
                        args=args,
                        logger=log)
  return results, log.getvalue()

def exercise_header_geostd():
  """A GeoStd file shows its data_comp_list block and none of the
  compound's restraints."""
  results, log = run_where(['ATP', 'display=header'])
  assert list(results.keys()) == ['geostd'], list(results.keys())
  assert 'data_comp_list' in log, log
  assert '_chem_comp.id' in log, log
  assert 'data_comp_ATP' not in log, log
  assert '_chem_comp_atom.' not in log, log

def exercise_header_ccd():
  """A CCD file, which has no data_comp_ blocks, shows only its _chem_comp
  items: ATP's atoms are in a loop, NA's single atom is not."""
  for code in ['ATP', 'NA']:
    results, log = run_where([code, 'sources=ccd', 'display=header'])
    assert list(results.keys()) == ['ccd'], list(results.keys())
    assert '_chem_comp.id' in log, log
    assert 'loop_' not in log, log
    assert '_chem_comp_atom.' not in log, log

def run():
  for relative_path in [
      os.path.join('chem_data', 'geostd', 'a', 'data_ATP.cif'),
      os.path.join('chem_data', 'chemical_components', 'a', 'data_ATP.cif'),
      os.path.join('chem_data', 'chemical_components', 'n', 'data_NA.cif'),
      ]:
    filename = libtbx.env.find_in_repositories(relative_path=relative_path,
                                               test=os.path.isfile)
    if filename is None:
      print('%s missing, skipping test' % relative_path)
      return
  exercise_header_geostd()
  exercise_header_ccd()
  print('OK')

if __name__ == '__main__':
  run()
