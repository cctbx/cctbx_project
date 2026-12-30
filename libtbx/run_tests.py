from __future__ import absolute_import, division, print_function
from libtbx import test_utils
import sys
import libtbx.load_env



tst_list_base = [
  "$D/tst_citation_encoding.py",
  "$D/metric_prefixes.py",
  "$D/tst_utils.py",
  "$D/tst_word_index_generator.py",
  "$D/test_utils/__init__.py",
  "$D/queuing_system_utils/pbs_utils.py",
  "$D/queuing_system_utils/sge_utils.py",
  "$D/queuing_system_utils/tst_processing.py",
  "$D/introspection.py",
  "$D/tst_thread_utils.py",
  "$D/tst_easy_mp.py",
  "$D/tst_easy_mp_state.py",
  "$D/tst_easy_pickle.py",
  "$D/tst_fully_buffered_timeout.py",
  "$D/tst_launchd_process.py",
  "$D/tst_external_program_launch.py",
  "$D/tst_xmlrpc_self_connect.py",
  "$D/tst_add_docstrings_with_ai.py",
  "$D/tst_scheduling.py",
  "$D/jobs/tst_manager.py",
  "$D/jobs/tst_local.py",
  "$D/jobs/tst_batch.py",
  "$D/jobs/tst_slurm.py",
  "$D/easy_run.py",
  "$D/tst_containers.py",
  "$D/tst_path.py",
  "$D/tst_math_utils.py",
  "$D/assert_utils.py",
  "$D/tst_str_utils.py",
  "$D/table_utils.py",
  "$D/tst_dlite.py",
  "$D/phil/tst_tokenizer.py",
  "$D/phil/tst.py",
  "$D/phil/tst_experimental.py",
  "$D/phil/tst_interface.py",
  "$D/tst_object_oriented_patterns.py",
  "$D/find_reference_cycles.py",
  "$D/tst_binary_search.py",
  "$D/tst_topological_sort.py",
  "$D/clusterTests.py",
  "$D/tst_citations.py",
  "$D/tst_python_code_parsing.py",
  "$D/tst_representation.py",
  "$D/tst_find_unused_imports.py",
  "$D/tst_program_template.py",
  "$D/tst_version.py",
  '$D/tst_easy_mp_multicore.py',
  "$D/tst_run_tests_parallel_unique_dirs.py",
  "$D/tst_run_tests_parallel_retry.py",
  "$D/tst_run_tests_parallel_timings.py",
  "$D/tst_t96_roster.py",
  "$D/tst_conda_dispatcher.py",
  "$D/tst_dispatcher_environment.py",
  "$D/tst_easy_qsub.py",
  "$D/auto_build/conda_build/tst_write_env_files.py",
  "$D/auto_build/conda_build/tst_create_custom_bin.py",
  "$D/auto_build/tst_install_conda.py",
  ]

try:
    # Only run these tests if langchain is available
    from langchain_core.documents import Document
    from langchain_core.prompts import PromptTemplate
    assert Document is not None
    assert PromptTemplate is not None

except ImportError as e:
    pass
else:
    # The list is kept in libtbx/langchain, so that a langchain change does
    # not need to change this file.
    from libtbx.langchain.tests import cctbx_test_list
    tst_list_base += cctbx_test_list.tst_list



# generally failing tests
tst_list_fail = [
  "$D/tst_xmlrpc_utils.py",
  ]
# failing tests on Windows, Python 2.7
tst_list_windows_fail = [
  "$D/tst_runtime_utils.py",
  ]
if sys.platform == 'win32':
  tst_list_fail += tst_list_windows_fail
else:
  tst_list_base += tst_list_windows_fail

# final lists
tst_list = tst_list_base
tst_list_expected_failures = tst_list_fail

def run():
  build_dir = None
  dist_dir = libtbx.env.dist_path("libtbx")

  test_utils.run_tests(build_dir, dist_dir, tst_list)

if (__name__ == "__main__"):
  run()
