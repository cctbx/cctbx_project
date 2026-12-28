"""
Tests of the wait for a refinement after a ligand has been fitted.

After phenix.ligandfit the model with the ligand is to be refined
before it is validated.  The wait was started and ended by words found
anywhere in a later command:

1. Any successful program whose command held "refine" ended the wait:
   phenix.molprobity refine_001_001.pdb, or phenix.pdbtools joining the
   ligand to refine_001_001.pdb with no folder named after ligandfit in
   the command.  The session then went on to validation and "complete"
   with a model and ligand that had never been refined together.

2. A refinement whose command held "ligandfit" (a file in
   LigandFit_run_1_/, a working folder named ligandfit_test) started
   the wait again, so that the step stayed "refine" after every
   refinement.

Now the wait is started by a run of phenix.ligandfit and ended by a
run of phenix.refine, as the entry's program name says.

Also new: a run with an empty result whose status is not a success
counts as failed, and a program name that holds a whole command is read
by its program alone.

Two more: phenix.real_space_refine, the refinement of a cryo-EM
session, ends the wait too (the limit of refinements then holds again);
and with phenix.refine excluded by the user an X-ray session is not
held for a refinement that cannot be run.

Kept as before: a run whose result says it failed changes nothing; an
entry that names no program changes nothing; the usual sequence
ligandfit, pdbtools, refine goes to validation.

The inputs are made-up file names and histories; no structure, map or
reflection file is opened.

Run with: python tests/tst_wait_for_refine_after_ligandfit.py
"""

import os
import sys

# Add parent directory to path for imports
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

# The agent modules import each other as libtbx.langchain.agent.<name>:
# make those names load from this tree.  The real libtbx is kept when it
# is there.
if 'libtbx.langchain' not in sys.modules:
  import types
  _base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
  try:
    import libtbx
  except ImportError:
    libtbx = types.ModuleType('libtbx')
    libtbx.__path__ = [_base_dir]
    sys.modules['libtbx'] = libtbx
  libtbx.langchain = types.ModuleType('libtbx.langchain')
  libtbx.langchain.__path__ = [_base_dir]
  libtbx.langchain.agent = types.ModuleType('libtbx.langchain.agent')
  libtbx.langchain.agent.__path__ = [os.path.join(_base_dir, 'agent')]
  libtbx.langchain.knowledge = types.ModuleType('libtbx.langchain.knowledge')
  libtbx.langchain.knowledge.__path__ = [os.path.join(_base_dir, 'knowledge')]
  sys.modules['libtbx.langchain'] = libtbx.langchain
  sys.modules['libtbx.langchain.agent'] = libtbx.langchain.agent
  sys.modules['libtbx.langchain.knowledge'] = libtbx.langchain.knowledge

import knowledge.yaml_loader
if 'libtbx.langchain.knowledge.yaml_loader' not in sys.modules:
  sys.modules['libtbx.langchain.knowledge.yaml_loader'] = knowledge.yaml_loader

from tests.tst_utils import assert_equal, assert_in, assert_not_in
from tests.tst_utils import assert_true

# Imported here, not inside a try: a failed import must fail the test.
from agent import workflow_state

OK = "SUCCESS: Command completed"


def _run(program, arguments, analysis=None, result=OK):
  """One history entry as the client records it."""
  entry = {"program": program, "command": "%s %s" % (program, arguments),
           "result": result}
  if analysis:
    entry["analysis"] = analysis
  return entry


def _state(history, files, directives=None, experiment_type="xray"):
  return workflow_state.detect_workflow_state(
    history, files, analysis=None, directives=directives or {},
    session_info={"experiment_type": experiment_type}, files_local=False)


WAIT = "needs_post_ligandfit_refine"
FILES = ["data.mtz", "model.pdb", "seq.fa", "lig.pdb", "PHASER.1.pdb",
         "refine_001_001.pdb", "refine_001_001.mtz"]
FITTED = FILES + ["LigandFit_run_1_/ligand_fit_1_1.pdb"]
START = [
  _run("phenix.xtriage", "data.mtz", {"resolution": 2.0}),
  _run("phenix.phaser", "data.mtz model.pdb seq.fa", {"tfz": 12.0}),
  _run("phenix.refine", "PHASER.1.pdb data.mtz",
       {"r_free": 0.24, "r_work": 0.20})]
LIGANDFIT = _run("phenix.ligandfit",
  "data=refine_001_001.mtz model=refine_001_001.pdb ligand=lig.pdb")
# the ligand joined to the model: three ways the command can read
PDBTOOLS_PLAIN = _run("phenix.pdbtools",
  "model_b.pdb fitted_1.pdb output.file_name=complex.pdb")
PDBTOOLS_REFINED_NAME = _run("phenix.pdbtools", "refine_001_001.pdb "
  "ligand_fit_1_1.pdb output.file_name=refine_001_001_with_ligand.pdb")
PDBTOOLS_IN_FOLDER = _run("phenix.pdbtools", "refine_001_001.pdb "
  "LigandFit_run_1_/ligand_fit_1_1.pdb "
  "output.file_name=refine_001_001_with_ligand.pdb")
JOINED = (PDBTOOLS_PLAIN, PDBTOOLS_REFINED_NAME, PDBTOOLS_IN_FOLDER)


def _wait(history):
  return workflow_state._analyze_history(history)[WAIT]


def test_a_file_named_refine_does_not_end_the_wait():
  """ligandfit, then pdbtools: the complex is still to be refined,
  whatever the files of the pdbtools command are called."""
  print("Test: a_file_named_refine_does_not_end_the_wait")
  assert_true(_wait(START + [LIGANDFIT]))
  for pdbtools in JOINED:
    history = START + [LIGANDFIT, pdbtools]
    assert_true(_wait(history), pdbtools["command"])
    state = _state(history, FITTED + ["refine_001_001_with_ligand.pdb",
                                      "complex.pdb"])
    assert_equal(state["step_info"]["step"], "refine", pdbtools["command"])
    assert_in("phenix.refine", state["valid_programs"])
    assert_not_in("STOP", state["valid_programs"])
  # that one refinement is offered with the limit of refinements
  # reached; once it has run, the limit holds again
  limit = {"stop_conditions": {"max_refine_cycles": 1}}
  files = FITTED + ["refine_001_001_with_ligand.pdb"]
  history = START + [LIGANDFIT, PDBTOOLS_REFINED_NAME]
  state = _state(history, files, limit)
  assert_in("phenix.refine", state["valid_programs"])
  assert_not_in("STOP", state["valid_programs"])
  refined = _run("phenix.refine", "refine_001_001_with_ligand.pdb "
    "refine_001_001.mtz", {"r_free": 0.23, "r_work": 0.20})
  state = _state(history + [refined], files + ["refine_002_001.pdb"], limit)
  assert_not_in("phenix.refine", state["valid_programs"])
  print("  PASSED")


def test_a_validation_of_a_refined_model_does_not_end_the_wait():
  """ligandfit, pdbtools, then phenix.molprobity refine_001_001.pdb:
  no refinement was run, so the session is not complete."""
  print("Test: a_validation_of_a_refined_model_does_not_end_the_wait")
  for program in ("phenix.molprobity", "phenix.model_vs_data",
                  "phenix.polder", "phenix.xtriage"):
    history = START + [LIGANDFIT, PDBTOOLS_PLAIN,
                       _run(program, "refine_001_001.pdb data.mtz")]
    assert_true(_wait(history), program)
  history = START + [LIGANDFIT, PDBTOOLS_PLAIN,
                     _run("phenix.molprobity", "refine_001_001.pdb")]
  state = _state(history, FITTED + ["complex.pdb"])
  assert_equal(state["step_info"]["step"], "refine")
  assert_in("phenix.refine", state["valid_programs"])
  assert_not_in("STOP", state["valid_programs"])
  print("  PASSED")


def test_a_refinement_ends_the_wait_whatever_its_files_are_called():
  """ligandfit, pdbtools, phenix.refine: the wait is over, also when
  the command names a file in LigandFit_run_1_/, the working folder is
  named after ligandfit, or the model is named as one refined in real
  space."""
  print("Test: a_refinement_ends_the_wait_whatever_its_files_are_called")
  for arguments in ("complex.pdb data.mtz",
                    "LigandFit_run_1_/complex.pdb data.mtz",
                    "complex.pdb data.mtz LigandFit_run_1_/lig.cif",
                    "/home/u/ligandfit_test/complex.pdb "
                    "/home/u/ligandfit_test/data.mtz",
                    "complex_real_space_refined_000.pdb data.mtz",
                    ""):
    history = START + [LIGANDFIT, PDBTOOLS_PLAIN,
                       _run("phenix.refine", arguments, {"r_free": 0.23})]
    assert_equal(_wait(history), False, arguments)
    state = _state(history, FITTED + ["complex.pdb", "refine_002_001.pdb",
                                      "refine_002_001.mtz"])
    assert_equal(state["step_info"]["step"], "validate", arguments)
  # the program is read from the entry's program name, not from the
  # first word of its command
  assert_equal(_wait(START + [LIGANDFIT, PDBTOOLS_PLAIN, {
    "program": "phenix.refine", "command": "", "result": OK}]), False)
  # a program recorded without "phenix." is the same program
  assert_equal(_wait(START + [LIGANDFIT, PDBTOOLS_PLAIN,
    _run("refine", "complex.pdb data.mtz", {"r_free": 0.23})]), False)
  print("  PASSED")


def test_what_does_not_change_the_wait_is_as_before():
  """Kept as before."""
  print("Test: what_does_not_change_the_wait_is_as_before")
  fitted = START + [LIGANDFIT, PDBTOOLS_PLAIN]
  # no ligand fitted: no wait
  assert_equal(_wait(START), False)
  # a failed ligandfit starts none; a failed refinement ends none
  failed = _run("phenix.ligandfit", "model=refine_001_001.pdb",
                result="FAILED: Sorry: no ligand found")
  assert_equal(_wait(START + [failed]), False)
  assert_true(_wait(fitted + [_run("phenix.refine", "complex.pdb data.mtz",
                                   result="FAILED: Sorry: bad input")]))
  # (an entry that names no program neither starts nor ends it:
  # tst_history_analysis.py)
  # a program that is no refinement does not end it
  assert_true(_wait(fitted + [_run("phenix.polder",
                                   "complex.pdb data.mtz")]))
  # a second ligandfit after the refinement starts it again
  refined = fitted + [_run("phenix.refine", "complex.pdb data.mtz")]
  assert_equal(_wait(refined), False)
  assert_true(_wait(refined + [LIGANDFIT]))
  print("  PASSED")


def test_a_failure_given_in_the_status_is_a_failure():
  """An entry can give its failure in its status, with an empty result
  (as the entries of tst_validation_cleared_by_later_model.py do).  A
  refinement that failed so does not end the wait, and a ligandfit
  that failed so starts none."""
  print("Test: a_failure_given_in_the_status_is_a_failure")
  fitted = START + [LIGANDFIT, PDBTOOLS_PLAIN]
  for arguments in ("complex.pdb data.mtz",
                    "LigandFit_run_1_/complex.pdb data.mtz"):
    failed = dict(_run("phenix.refine", arguments, result=""),
                  status="FAILED")
    assert_true(_wait(fitted + [failed]), arguments)
    state = _state(fitted + [failed], FITTED + ["complex.pdb"])
    assert_equal(state["step_info"]["step"], "refine", arguments)
    assert_in("phenix.refine", state["valid_programs"])
    # a status of success is one
    done = dict(failed, status="SUCCESS")
    assert_equal(_wait(fitted + [done]), False, arguments)
  failed = dict(_run("phenix.ligandfit", "model=refine_001_001.pdb",
                     result=""), status="FAILED")
  assert_equal(_wait(START + [failed]), False)
  print("  PASSED")


def test_the_user_excluded_the_refinement():
  """phenix.refine is on the user's skip list: after ligandfit and
  pdbtools the session is not held in the refinement step, whatever the
  pdbtools files are called.  It goes to validation and is complete
  after it."""
  print("Test: the_user_excluded_the_refinement")
  skip = {"workflow_preferences": {"skip_programs": ["phenix.refine"]}}
  for pdbtools in JOINED:
    history = START + [LIGANDFIT, pdbtools]
    files = FITTED + ["refine_001_001_with_ligand.pdb", "complex.pdb"]
    state = _state(history, files, skip)
    assert_equal(state["step_info"]["step"], "validate", pdbtools["command"])
    assert_in("phenix.molprobity", state["valid_programs"])
    state = _state(history + [_run("phenix.molprobity", "complex.pdb",
      {"clashscore": 4.0})], files, skip)
    assert_equal(state["step_info"]["step"], "complete", pdbtools["command"])
    # another program on the skip list leaves the wait as it is
    other = {"workflow_preferences": {"skip_programs": ["phenix.polder"]}}
    state = _state(history, files, other)
    assert_equal(state["step_info"]["step"], "refine", pdbtools["command"])
    assert_in("phenix.refine", state["valid_programs"])
  print("  PASSED")


def test_a_real_space_refinement_ends_the_wait():
  """Cryo-EM: after ligandfit and pdbtools, phenix.real_space_refine
  refines the model with the ligand and ends the wait, whatever the
  files are called; the user's limit of refinements holds again."""
  print("Test: a_real_space_refinement_ends_the_wait")
  rsr = _run("phenix.real_space_refine", "model.pdb map.ccp4",
             {"map_cc": 0.65})
  start = [_run("phenix.mtriage", "map.ccp4", {"resolution": 3.0}), rsr,
    _run("phenix.ligandfit", "model=model_real_space_refined_000.pdb "
         "map=map.ccp4 ligand=lig.pdb")]
  files = ["map.ccp4", "model.pdb", "seq.fa", "lig.pdb",
    "model_real_space_refined_000.pdb", "complex_refined.pdb",
    "LigandFit_run_1_/ligand_fit_1_1.pdb"]
  limit = {"stop_conditions": {"max_refine_cycles": 2}}
  for joined in ("model_real_space_refined_000.pdb ligand_fit_1_1.pdb "
                 "output.file_name=complex_refined.pdb",
                 "protein.pdb fitted.pdb output.file_name=complex.pdb"):
    history = start + [_run("phenix.pdbtools", joined)]
    assert_true(_wait(history), joined)
    again = _run("phenix.real_space_refine", "complex_refined.pdb map.ccp4",
                 {"map_cc": 0.66})
    assert_equal(_wait(history + [again]), False, joined)
    state = _state(history + [again], files + [
      "complex_refined_real_space_refined_000.pdb"], limit, "cryoem")
    assert_not_in("phenix.real_space_refine", state["valid_programs"], joined)
    # phenix.refine on the skip list is not the refinement of this
    # session: the refinement with the ligand is still offered past
    # the limit
    skip = {"workflow_preferences": {"skip_programs": ["phenix.refine"]},
            "stop_conditions": {"max_refine_cycles": 1}}
    state = _state(history, files, skip, "cryoem")
    assert_in("phenix.real_space_refine", state["valid_programs"], joined)
    # with phenix.real_space_refine itself excluded the limit counts
    skip["workflow_preferences"]["skip_programs"] = [
      "phenix.real_space_refine"]
    state = _state(history, files, skip, "cryoem")
    assert_in("STOP", state["valid_programs"], joined)
  print("  PASSED")


def test_a_program_name_that_holds_a_whole_command():
  """An entry whose program name is a whole command is read by the
  program alone: its file names neither end nor start the wait."""
  print("Test: a_program_name_that_holds_a_whole_command")
  fitted = START + [LIGANDFIT, PDBTOOLS_PLAIN]
  for name in ("phenix.molprobity refine_001_001.pdb",
               "phenix.polder refine_001_001.pdb data.mtz"):
    entry = {"program": name, "command": name, "result": OK}
    assert_true(_wait(fitted + [entry]), name)
  name = "phenix.molprobity LigandFit_run_1_/ligand_fit_1_1.pdb"
  assert_equal(_wait(
    START + [{"program": name, "command": name, "result": OK}]), False)
  name = "phenix.refine LigandFit_run_1_/complex.pdb data.mtz"
  assert_equal(_wait(
    fitted + [{"program": name, "command": name, "result": OK}]), False)
  print("  PASSED")


# =============================================================================
# RUN ALL TESTS
# =============================================================================

def run_all_tests():
  """Run all tests with fail-fast behavior (cctbx style)."""
  from tests.tst_utils import run_tests_with_fail_fast
  run_tests_with_fail_fast()


if __name__ == "__main__":
  run_all_tests()
