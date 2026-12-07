"""install_conda.py picks the Python interpreter of a conda environment.
Every platform must use the regular interpreter: bin/python on Linux and
macOS, python.exe on Windows. macOS used to run through the python.app
bundle, which GUI toolkits no longer need."""
import io
import os

from libtbx.auto_build.install_conda import conda_manager

def exercise_get_conda_python():
  prefix = os.path.join(os.sep, "root", "conda_base")
  m = conda_manager(root_dir=os.sep, conda_env=prefix, check_file=False,
                    log=io.StringIO())
  for system in ("Darwin", "Linux"):
    m.system = system
    python = m.get_conda_python(conda_env=prefix, check_file=False)
    assert python == os.path.join(prefix, "bin", "python"), (system, python)
  m.system = "Windows"
  python = m.get_conda_python(conda_env=prefix, check_file=False)
  assert python == os.path.join(prefix, "python.exe"), python

def exercise_python_versions():
  """bootstrap.py and install_conda.py accept Python 3.11 to 3.14 only, and
  install_conda.py accepts every version that bootstrap.py passes to it."""
  import sys
  import tempfile
  from libtbx import easy_run
  import libtbx.auto_build.bootstrap as bootstrap
  import libtbx.auto_build.install_conda as install_conda

  supported = ['311', '312', '313', '314']
  m = conda_manager(root_dir=os.sep, conda_env=os.sep, check_file=False,
                    log=io.StringIO())
  m.root_dir = tempfile.mkdtemp(dir=os.getcwd())
  m.conda_base = m.root_dir
  for python in ['310'] + supported:
    # the command lines; bootstrap.py passes its --python to install_conda.py
    for script in (bootstrap.__file__, install_conda.__file__):
      result = easy_run.fully_buffered(
        [sys.executable, script, '--python=' + python, '--help'])
      assert (result.return_code == 0) == (python in supported), \
        (script, python, result.return_code)
    # the check in create_environment, which runs before any file is read
    try:
      m.create_environment(builder='cctbx', python=python)
    except RuntimeError as e:
      if python in supported:
        # the environment file is missing from the empty root directory
        assert 'is not available' in str(e), str(e)
      else:
        assert 'Only Python 3.11 to 3.14' in str(e), str(e)
    else:
      raise AssertionError('create_environment found an environment file')

if __name__ == "__main__":
  exercise_get_conda_python()
  exercise_python_versions()
  print("OK")
