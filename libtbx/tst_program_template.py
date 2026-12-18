from __future__ import absolute_import, division, print_function

import sys

import libtbx.phil
from libtbx.program_template import ProgramTemplate
from libtbx.utils import multi_out
from libtbx.version import get_version

# =============================================================================
class TestProgram(ProgramTemplate):

  master_phil = """
parameter_a = None
  .type = str
parameter_b = 0
  .type = int
parameter_c = None
  .type = float
"""

class TestVersionProgram(ProgramTemplate):

  version = 'abc'

  master_phil = """
parameter_a = None
  .type = str
parameter_b = 0
  .type = int
parameter_c = None
  .type = float
"""

working_phil = libtbx.phil.parse("parameter_a = not None\nparameter_b = 5")

# -----------------------------------------------------------------------------
def test_phil():
  master_phil = libtbx.phil.parse(TestProgram.master_phil)
  required_output_phil = libtbx.phil.parse(ProgramTemplate.output_phil_str)
  master_phil.adopt_scope(required_output_phil)

  params = master_phil.fetch(working_phil).extract()
  logger = multi_out()
  logger.register('stdout', sys.stdout)
  test_program = TestProgram(None, params, master_phil, logger)

  full_phil = libtbx.phil.parse(test_program.get_program_phil_str())
  full = master_phil.fetch(full_phil).extract()
  assert full.parameter_a == 'not None'
  assert full.parameter_b == 5
  assert full.parameter_c is None
  assert 'parameter_c' in test_program.get_program_phil_str()
  assert 'parameter_c' not in test_program.get_program_phil_str(True)

  assert test_program.get_default_output_filename() == 'cctbx_program_000'
  assert test_program.get_default_output_filename(prefix='abc') == 'abc_000'
  assert test_program.get_default_output_filename(suffix='abc') == 'cctbx_programabc_000'
  assert test_program.get_default_output_filename(serial=999) == 'cctbx_program_999'
  assert test_program.get_default_output_filename(prefix='abc', suffix='def', serial=123) == 'abcdef_123'

  test_program.params.output.prefix = 'prefix'
  test_program.params.output.suffix = 'suffix'
  test_program.params.output.serial = 7
  assert test_program.get_default_output_filename() == 'prefixsuffix_007'
  assert test_program.get_default_output_filename(prefix='abc') == 'abcsuffix_007'
  assert test_program.get_default_output_filename(suffix='abc') == 'prefixabc_007'
  assert test_program.get_default_output_filename(serial=999) == 'prefixsuffix_999'

  try:
    test_program.get_default_output_filename(serial='abc')
  except ValueError as e:
    if str(e) != 'The serial argument should be an integer.':
      raise

# -----------------------------------------------------------------------------
def test_version():
  assert TestProgram.get_version() == get_version()
  assert TestVersionProgram.get_version() == TestVersionProgram.version

# -----------------------------------------------------------------------------
def test_file_lookup_keeps_lists():
  """Asking whether a file is assigned to a parameter leaves list-valued
  parameters of repeated scopes as they were.

  Three wavelength scopes with group 1, 2 and 2 3: after four
  _fn_is_assigned look-ups each scope has its own group list (the first
  one still the same object), and _params_as_dict gives [1, 2, 2, 3]."""
  master_phil = libtbx.phil.parse("""
wavelength
  .multiple = True
{
  data = None
    .type = path
  group = 1
    .type = ints
}
""")
  working = libtbx.phil.parse("""
wavelength {
  data = first.sca
  group = 1
}
wavelength {
  data = second.sca
  group = 2
}
wavelength {
  data = third.sca
  group = 2 3
}
""")
  program = ProgramTemplate(
    None, master_phil.fetch(working).extract(), master_phil)
  first_group = program.params.wavelength[0].group
  for fn in ('first.sca', 'second.sca', 'third.sca'):
    assert program._fn_is_assigned(fn), fn
  assert not program._fn_is_assigned('other.sca')
  groups = [w.group for w in program.params.wavelength]
  assert groups == [[1], [2], [2, 3]], groups
  assert program.params.wavelength[0].group is first_group
  assert program._params_as_dict()['wavelength.group'] == [1, 2, 2, 3]
  groups = [w.group for w in program.params.wavelength]
  assert groups == [[1], [2], [2, 3]], groups

# =============================================================================
if __name__ == '__main__':
  test_phil()
  test_file_lookup_keeps_lists()
