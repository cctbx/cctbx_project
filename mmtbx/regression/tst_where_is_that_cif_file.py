"""Check mmtbx.where_is_that_cif_file: display=header and the sources given
as words after the code on the command line."""
import os
from io import StringIO

import libtbx.load_env
from libtbx.utils import Sorry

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
  """A GeoStd file shows its comments and data_comp_list block and none of
  the compound's restraints."""
  results, log = run_where(['ATP', 'display=header'])
  assert list(results.keys()) == ['geostd'], list(results.keys())
  first_line = results['geostd']['lines'].splitlines()[0]
  assert first_line.startswith('# '), first_line
  assert first_line in log, log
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

def exercise_header_upper_case():
  """CIF keywords are case-insensitive: a user file that spells the block
  DATA_comp_ATP also shows none of the compound's restraints."""
  results, log = run_where(['ATP', 'display=oneline'])
  lines = results['geostd']['lines'].replace('data_comp_ATP', 'DATA_comp_ATP')
  assert lines.count('DATA_comp_ATP') == 1
  user_dir = 'tst_where_is_that_cif_file_user'
  os.makedirs(os.path.join(user_dir, 'a'), exist_ok=True)
  with open(os.path.join(user_dir, 'a', 'data_ATP.cif'), 'w') as f:
    f.write(lines)
  results, log = run_where(['ATP', 'sources=user', 'user_dir=%s' % user_dir,
                            'display=header'])
  assert list(results.keys()) == ['user'], list(results.keys())
  assert 'data_comp_list' in log, log
  assert 'DATA_comp_ATP' not in log, log
  assert '_chem_comp_atom.' not in log, log

def exercise_source_argument():
  """The words after the code on the command line choose the sources."""
  results, log = run_where(['ATP', 'ccd', 'display=oneline'])
  assert list(results.keys()) == ['ccd'], list(results.keys())
  results, log = run_where(['ATP', 'geostd', 'ccd', 'display=oneline'])
  assert sorted(results.keys()) == ['ccd', 'geostd'], list(results.keys())

def exercise_unknown_source():
  """An unknown source after the code raises Sorry naming the valid
  sources."""
  for args in [['ATP', 'bogus'], ['ATP', 'ccd', 'bogus']]:
    raised = False
    try:
      run_where(args)
    except Sorry as e:
      raised = True
      assert 'bogus' in str(e) and 'geostd' in str(e), str(e)
    assert raised, 'Sorry expected for %s' % args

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
  exercise_header_upper_case()
  exercise_source_argument()
  exercise_unknown_source()
  print('OK')

if __name__ == '__main__':
  run()
