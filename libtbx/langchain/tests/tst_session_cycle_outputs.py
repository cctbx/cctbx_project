"""
Tests that the metrics of a cycle go to the files the cycle wrote.

The client lists, among the output files of a cycle, the files the
command took as input (the program's log names them) and the files
written by earlier cycles (every file newer than the start of the
session).  The session gave each listed file the metrics of the cycle.

Seen in a live run: after phenix.autobuild (R-free 0.3700), a
refinement of its model (R-free 0.3679) listed that model first among
its outputs.  The AutoBuild model was scored again with the R-free of
the refinement and stayed the best model; the refined model, with the
same score in the same cycle, did not replace it.  Three refinements in
a row started from the AutoBuild model, and the run ended as "no
progress".  The same way, an older map-coefficients file listed before
the new one became the "most recent".

Now a listed file is left out when it is as it was before the cycle ran
(the same size and modification time as recorded when the command was
decided, or when an earlier cycle listed or found it).  That is asked
once, when the result is recorded, and the files kept are saved with
the cycle: the best files rebuilt from the saved session, and after
cycles are removed, are those of the run.  A program that writes no
model (phenix.model_vs_data) gives its metrics to the model its command
names (before: to every model it listed), also when the other model
was only named by an earlier command or is seen for the first time.
The files kept are saved by their full paths, so a session read again
from another folder has the same best files.

Kept as before: a file that a cycle writes again is its output; so is
an output file that the command names; a file found in a cycle's
folder is still added; a cycle recorded with no such record (a session
saved earlier, files that are not on this machine, a project folder
that was moved) is read as before.

The files are stubs made in a new folder; no program is run.

Run with: python tests/tst_session_cycle_outputs.py
"""

import os
import shutil
import sys
import tempfile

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

from tests.tst_utils import assert_equal, assert_in, assert_true

# Imported here, not inside a try: a failed import must fail the test.
from agent.session import AgentSession

# The result texts of the live run (the client's metrics report)
REPORT = ("SUCCESS: Command completed without errors\n\n" + "*" * 50
  + "\nFINAL QUALITY METRICS REPORT:\n" + "-" * 50
  + "\nAngles Rmsd: 1.51\nBonds Rmsd: 0.0100\nClashscore: 20.38\n"
  + "R Free: %s\nR Work: %s\nResolution: %s\n" + "*" * 50)
AUTOBUILD = REPORT % ("0.3700", "0.2500", "3.01")
REFINE = REPORT % ("0.3679", "0.2439", "3.00")
REFINE_BETTER = REPORT % ("0.3500", "0.2400", "3.00")

INPUT_MODEL = os.path.join("inputs", "beta_blip_autobuild.pdb")
INPUT_DATA = os.path.join("inputs", "beta_blip_data.mtz")
BUILT = os.path.join("AutoBuild_run_1_", "overall_best.pdb")
BUILT_DATA = os.path.join("AutoBuild_run_1_", "overall_best_refine_data.mtz")
# The output files of the four cycles of the live run, in the order of
# its session file (cycle 1 without the copies in TEMP0)
LIVE_OUTPUTS = {
  1: [BUILT,
      os.path.join("AutoBuild_run_1_", "overall_best_final_refine_001.pdb"),
      os.path.join("AutoBuild_run_1_", "overall_best_placed.pdb"),
      os.path.join("AutoBuild_run_1_", "overall_best_refine_map_coeffs.mtz"),
      BUILT_DATA,
      os.path.join("AutoBuild_run_1_", "overall_best_denmod_map_coeffs.mtz")],
  2: [BUILT, BUILT_DATA, "refine_001_001.mtz", "refine_001_001.pdb"],
  3: [BUILT, BUILT_DATA, "refine_002_001.mtz", "refine_001_001.mtz",
      "refine_002_001.pdb", "refine_001_001.pdb"],
  4: [BUILT, BUILT_DATA, "refine_001_001.pdb", "refine_003_001.mtz",
      "refine_003_001.pdb", "refine_001_001.mtz", "refine_002_001.pdb",
      "refine_002_001.mtz"],
}


def _write(path, n_atoms=300):
  """A stub file; a model of n_atoms atoms (its size tells two apart)."""
  folder = os.path.dirname(path)
  if folder and not os.path.isdir(folder):
    os.makedirs(folder)
  with open(path, "w", encoding="utf-8") as f:
    if path.endswith(".pdb"):
      f.write("CRYST1   50.000   60.000   70.000  90.00  90.00  90.00 "
              "P 21 21 21\n")
      for i in range(1, n_atoms + 1):
        f.write("ATOM  %5d  CA  ALA A%4d    %8.3f%8.3f%8.3f  1.00 20.00"
                "           C\n" % (i, i, i * 0.1, 1.0, 2.0))
    else:
      f.write("stub %d\n" % n_atoms)
  return path


class _Folder(object):
  """A new working folder that is the current folder while in use.

  The best-files tracker passes over a file with /tmp/ (or another
  such word) in its full path as an intermediate file, and the system's
  temporary folder can have such a path.  That rule is not what these
  tests are about, so it is set aside while the folder is in use: the
  same is then asked on every machine.
  """
  def __enter__(self):
    self.start = os.getcwd()
    self.path = tempfile.mkdtemp(prefix="tst_session_cycle_outputs_")
    os.chdir(self.path)
    self.tracker = sys.modules[AgentSession.__module__].BestFilesTracker
    self.rule = self.tracker._is_intermediate_file
    self.tracker._is_intermediate_file = lambda tracker, path: False
    return self

  def __exit__(self, *args):
    self.tracker._is_intermediate_file = self.rule
    os.chdir(self.start)
    shutil.rmtree(self.path, ignore_errors=True)


def _session():
  """A session with the inputs of the live run."""
  _write(INPUT_MODEL)
  _write(INPUT_DATA)
  session = AgentSession(session_dir=os.getcwd())
  session.data["experiment_type"] = "xray"
  return session


def _cycle(session, number, program, command, result, listed):
  """Record a cycle as the client does: the decision, then the run (the
  listed files that are not there yet are written), then the result."""
  session.record_decision(number, program=program, command=command)
  for path in listed:
    if not os.path.exists(path):
      _write(path)
  session.record_result(number, result, output_files=list(listed))


def _written(*args):
  """session.written_in_cycle (imported here: where it is missing, the
  tests that do not use it still say what they find)."""
  from agent.session import written_in_cycle
  return written_in_cycle(*args)


def _best(session, category="model"):
  return session.best_files.best.get(category)


def _check_rebuilt(session, refined, cycle):
  """Rebuild the best files from the saved cycles and require the
  refined model, of that cycle, as the best model.  (The rebuilt paths
  are absolute.)"""
  session._rebuild_best_files_from_cycles()
  assert_equal(_best(session).path, os.path.abspath(refined))
  assert_equal(_best(session).cycle, cycle)


def _autobuild(session, outputs=LIVE_OUTPUTS):
  _cycle(session, 1, "phenix.autobuild",
    "phenix.autobuild data=%s model=%s" % (INPUT_DATA, INPUT_MODEL),
    AUTOBUILD, outputs[1])


def _refine(session, number, model, listed, result=REFINE):
  _cycle(session, number, "phenix.refine",
    "phenix.refine %s %s output.prefix=refine_%03d" % (
      model, BUILT_DATA, number - 1), result, listed)


def _live_run(session):
  """The four cycles; each refinement is given the best model there is.
  Returns the model each refinement was given."""
  _autobuild(session)
  taken = []
  for number in (2, 3, 4):
    taken.append(_best(session).path)
    _refine(session, number, taken[-1], LIVE_OUTPUTS[number])
  return taken


def test_the_input_model_is_not_given_the_metrics_of_the_refinement():
  """The live run: the refined model is the best model after each
  refinement, and the next refinement starts from it."""
  print("Test: the_input_model_is_not_given_the_metrics_of_the_refinement")
  with _Folder():
    session = _session()
    _autobuild(session)
    assert_equal(_best(session).path, BUILT)
    assert_equal(_best(session).metrics.get("r_free"), 0.37)
    _refine(session, 2, BUILT, LIVE_OUTPUTS[2])
    assert_equal(_best(session).path, "refine_001_001.pdb")
    assert_equal(_best(session).metrics.get("r_free"), 0.3679)
  with _Folder():
    session = _session()
    taken = _live_run(session)
    assert_equal(taken, [BUILT, "refine_001_001.pdb", "refine_002_001.pdb"])
    # cycle 4 lists refine_001_001.pdb before refine_003_001.pdb
    assert_equal(_best(session).path, "refine_003_001.pdb")
    assert_equal(_best(session).cycle, 4)
  print("  PASSED")


def test_an_input_model_of_the_user_is_not_given_the_metrics():
  """The same for a model no cycle wrote: a refined model the user
  gives as input, listed among the outputs of its refinement."""
  print("Test: an_input_model_of_the_user_is_not_given_the_metrics")
  with _Folder():
    given = _write(os.path.join("inputs", "earlier_refine_007.pdb"))
    session = _session()
    _cycle(session, 1, "phenix.refine",
      "phenix.refine %s %s output.prefix=refine_001" % (given, INPUT_DATA),
      REFINE, [given, "refine_001_001.pdb", "refine_001_001.mtz"])
    assert_equal(_best(session).path, "refine_001_001.pdb")
  print("  PASSED")


def test_an_earlier_output_listed_again_is_not_the_most_recent():
  """Map coefficients: the most recent file wins.  An older file listed
  before the new one is not the output of the later cycle."""
  print("Test: an_earlier_output_listed_again_is_not_the_most_recent")
  with _Folder():
    session = _session()
    _autobuild(session)
    _refine(session, 2, BUILT, ["refine_001_001.mtz", "refine_001_001.pdb"])
    assert_equal(_best(session, "map_coeffs_mtz").path, "refine_001_001.mtz")
    _refine(session, 3, "refine_001_001.pdb",
      ["refine_001_001.mtz", "refine_001_001.pdb",
       "refine_002_001.mtz", "refine_002_001.pdb"])
    assert_equal(_best(session, "map_coeffs_mtz").path, "refine_002_001.mtz")
    assert_equal(_best(session).path, "refine_002_001.pdb")
  print("  PASSED")


def test_the_best_files_rebuilt_from_the_saved_cycles_are_the_same():
  """A session read again replays its cycles: the same best model."""
  print("Test: the_best_files_rebuilt_from_the_saved_cycles_are_the_same")
  with _Folder():
    session = _session()
    _live_run(session)
    _check_rebuilt(session, "refine_003_001.pdb", 4)
  print("  PASSED")


def test_a_file_written_again_is_an_output():
  """Kept as before: a cycle that writes a file an earlier cycle wrote
  (the same name) gives it its metrics."""
  print("Test: a_file_written_again_is_an_output")
  with _Folder():
    session = _session()
    _autobuild(session)
    _refine(session, 2, BUILT, ["refine_001_001.pdb", "refine_001_001.mtz"])
    assert_equal(_best(session).metrics.get("r_free"), 0.3679)
    session.record_decision(3, program="phenix.refine",
      command="phenix.refine %s %s output.prefix=refine_001" % (
        BUILT, BUILT_DATA))
    # the program writes it again: another size, and (as on a file
    # system that keeps coarse times) the same time
    old = os.stat("refine_001_001.pdb")
    _write("refine_001_001.pdb", n_atoms=310)
    os.utime("refine_001_001.pdb", ns=(old.st_atime_ns, old.st_mtime_ns))
    session.record_result(3, REFINE_BETTER,
      output_files=["refine_001_001.pdb"])
    assert_equal(_best(session).path, "refine_001_001.pdb")
    assert_equal(_best(session).cycle, 3)
    assert_equal(_best(session).metrics.get("r_free"), 0.35)
    # written again with the same size: its time tells
    session.record_decision(4, program="phenix.refine",
      command="phenix.refine %s %s output.prefix=refine_001" % (
        BUILT, BUILT_DATA))
    _write("refine_001_001.pdb", n_atoms=310)
    status = os.stat("refine_001_001.pdb")
    os.utime("refine_001_001.pdb", ns=(
      status.st_atime_ns, old.st_mtime_ns + 5000000))
    session.record_result(4, REPORT % ("0.3400", "0.2300", "3.00"),
      output_files=["refine_001_001.pdb"])
    assert_equal(_best(session).cycle, 4)
    assert_equal(_best(session).metrics.get("r_free"), 0.34)
    # ... also next to another model that the cycle wrote
    cycles = session.data["cycles"]
    listed = ["refine_001_001.pdb", _write("refine_004_001.pdb")]
    assert_equal(_written(cycles, cycles[3], listed,
      session.best_files._classify_category), listed)
  print("  PASSED")


def test_an_output_file_that_the_command_names_is_an_output():
  """Kept as before: a file the command names and the program then
  writes (it was not there, or it is written anew) is an output."""
  print("Test: an_output_file_that_the_command_names_is_an_output")
  for there_before in (False, True):
    with _Folder():
      session = _session()
      _autobuild(session)
      if there_before:
        _write("refine_001_001.pdb", n_atoms=200)
      session.record_decision(2, program="phenix.refine",
        command="phenix.refine %s %s output.file_name=refine_001_001.pdb" % (
          BUILT, BUILT_DATA))
      _write("refine_001_001.pdb", n_atoms=300)
      session.record_result(2, REFINE, output_files=["refine_001_001.pdb"])
      assert_equal(_best(session).path, "refine_001_001.pdb", there_before)
      assert_equal(_best(session).cycle, 2, there_before)
      # the client records the decision again after the run when another
      # program ran than was decided: the file is still the output
      session.record_decision(2, program="phenix.refine",
        command="phenix.refine %s %s output.file_name=refine_001_001.pdb" % (
          BUILT, BUILT_DATA))
      _check_rebuilt(session, "refine_001_001.pdb", 2)
  print("  PASSED")


def test_a_session_read_again_from_its_file_is_the_same():
  """The records are saved with the session: a new session object made
  from the saved file has the same best model.  A file found in a
  cycle's folder that was never listed (so has no record for that
  cycle) is compared as it is now."""
  print("Test: a_session_read_again_from_its_file_is_the_same")
  with _Folder():
    session = _session()
    _live_run(session)
    session.save()
    again = AgentSession(session_dir=os.getcwd())
    assert_equal(len(again.data["cycles"]), 4)
    _check_rebuilt(again, "refine_003_001.pdb", 4)
  with _Folder():
    # a file found in the cycle's folder: it has a record from when the
    # command was decided and none from the cycle's list
    session = _session()
    _autobuild(session)
    session.record_decision(2, program="phenix.refine",
      command="phenix.refine %s %s" % (BUILT, BUILT_DATA))
    _write("refine_001_001.pdb")
    session.record_result(2, REFINE, output_files=["refine_001_001.pdb"])
    cycles = session.data["cycles"]
    found = [BUILT, "refine_001_001.pdb"]
    assert_equal(_written(cycles, cycles[1], found),
                 ["refine_001_001.pdb"])
    _write(BUILT, n_atoms=310)   # written again since
    assert_equal(_written(cycles, cycles[1], found), found)
  print("  PASSED")


def test_a_program_that_only_measures_gives_its_metrics_to_its_input():
  """Kept as before: phenix.model_vs_data writes no model; the R-free
  it reports is of the model it was given, which it lists."""
  print("Test: a_program_that_only_measures_gives_its_metrics_to_its_input")
  with _Folder():
    session = _session()
    _autobuild(session)
    _cycle(session, 2, "phenix.model_vs_data",
      "phenix.model_vs_data %s %s" % (BUILT, BUILT_DATA),
      REPORT % ("0.3000", "0.2500", "3.01"), [BUILT])
    assert_equal(_best(session).path, BUILT)
    assert_equal(_best(session).metrics.get("r_free"), 0.30)
    # the files the command names were recorded at the decision only
    cycle = session.data["cycles"][1]
    assert_equal(sorted(cycle["input_file_stamps"]),
      sorted(os.path.realpath(f) for f in (BUILT, BUILT_DATA)))
    session.record_decision(2, reasoning="corrected after the run",
      command="phenix.model_vs_data %s" % INPUT_MODEL)
    assert_equal(sorted(cycle["input_file_stamps"]),
      sorted(os.path.realpath(f) for f in (BUILT, BUILT_DATA)))
    # a worse refinement of it does not take its place
    _refine(session, 3, BUILT, [BUILT, "refine_002_001.pdb"],
      result=REPORT % ("0.3600", "0.2500", "3.01"))
    assert_equal(_best(session).path, BUILT)
    assert_equal(_best(session).metrics.get("r_free"), 0.30)
  print("  PASSED")


def test_the_rebuild_after_removing_cycles_is_the_same():
  """session_tools.rebuild_best_files (used when cycles are removed)
  gives the metrics of a cycle to the files it wrote, as the session
  does."""
  print("Test: the_rebuild_after_removing_cycles_is_the_same")
  from agent import session_tools
  with _Folder():
    session = _session()
    _live_run(session)
    data = session.data
    session_tools.rebuild_best_files(data)
    best = data["best_files"]["best"]["model"]
    assert_equal(os.path.abspath(best["path"]),
      os.path.abspath("refine_003_001.pdb"))
    assert_equal(best["cycle"], 4)
  print("  PASSED")


def test_a_file_found_in_the_folder_is_still_added():
  """Kept as before: map coefficients that a refinement wrote and the
  client did not list are found next to its data file and become the
  most recent ones; new: with a record of their own."""
  print("Test: a_file_found_in_the_folder_is_still_added")
  with _Folder():
    session = _session()
    _autobuild(session)
    session.record_decision(2, program="phenix.refine",
      command="phenix.refine %s %s output.prefix=refine_001" % (
        BUILT, BUILT_DATA))
    for name in ("refine_001_001.pdb", "refine_001_data.mtz",
                 "refine_001_001.mtz"):
      _write(name)
    session.record_result(2, REFINE,
      output_files=["refine_001_001.pdb", "refine_001_data.mtz"])
    found = _best(session, "map_coeffs_mtz").path
    assert_equal(os.path.basename(found), "refine_001_001.mtz")
    cycle = session.data["cycles"][1]
    assert_true(found in cycle["output_files"])
    assert_true(os.path.realpath(found) in cycle["output_file_stamps"])
    # it is saved as a file found for the cycle, and the rebuild after
    # cycles are removed scores it too
    assert_equal(cycle["found_files"], [found])
    cycle["output_files"].remove(found)
    from agent import session_tools
    session_tools.rebuild_best_files(session.data)
    assert_true(found in [entry["path"] for entry in
      session.data["best_files"]["best"].values()])
    # a file the user gave, that no cycle listed, is a known file
    session.data["original_files"] = [INPUT_MODEL]
    assert_true(os.path.realpath(INPUT_MODEL) in session._known_files())
  print("  PASSED")


def test_files_that_are_not_here_are_read_as_before():
  """Kept as before: with no file to look at (a session of another
  machine) nothing can be told, and every listed file is evaluated."""
  print("Test: files_that_are_not_here_are_read_as_before")
  with _Folder():
    session = AgentSession(session_dir=os.getcwd())
    session.data["experiment_type"] = "xray"
    there = os.path.join("elsewhere", BUILT)
    refined = os.path.join("elsewhere", "refine_001_001.pdb")
    session.record_decision(1, program="phenix.autobuild",
      command="phenix.autobuild data=d.mtz model=m.pdb")
    session.record_result(1, AUTOBUILD, output_files=[there])
    assert_equal(_best(session).path, there)
    session.record_decision(2, program="phenix.refine",
      command="phenix.refine %s d.mtz" % there)
    session.record_result(2, REFINE_BETTER, output_files=[refined, there])
    assert_equal(_best(session).path, refined)
    assert_equal(_best(session).cycle, 2)
    # and the listed input is still evaluated: with the refined model
    # left out of the list it is the best model of cycle 2
    session.record_decision(3, program="phenix.refine",
      command="phenix.refine %s d.mtz" % there)
    session.record_result(3, REPORT % ("0.3400", "0.2300", "3.00"),
      output_files=[there])
    assert_equal(_best(session).path, there)
    assert_true(_best(session).cycle == 3)
  print("  PASSED")


def _absolute(names):
  return [os.path.abspath(name) for name in names]


def test_a_measurement_goes_to_the_model_it_was_given_only():
  """A program that only measures lists older models with the one it
  was given: the R-free it reports goes to the model its command
  names, and to no other.  (All the listed models had it before.)  The
  most recent map coefficients stay the most recent."""
  print("Test: a_measurement_goes_to_the_model_it_was_given_only")
  with _Folder():
    session = _session()
    _autobuild(session)
    _refine(session, 2, BUILT, LIVE_OUTPUTS[2], result=REFINE_BETTER)
    _refine(session, 3, "refine_001_001.pdb", LIVE_OUTPUTS[3])
    assert_equal(_best(session).path, "refine_001_001.pdb")
    listed = [BUILT, "refine_001_001.pdb", "refine_001_001.mtz",
              "refine_002_001.pdb", "refine_002_001.mtz"]
    _cycle(session, 4, "phenix.model_vs_data",
      "phenix.model_vs_data refine_002_001.pdb %s" % BUILT_DATA,
      REPORT % ("0.3000", "0.2500", "3.00"), listed)
    cycles = session.data["cycles"]
    assert_equal(_written(cycles, cycles[3], listed,
      session.best_files._classify_category), ["refine_002_001.pdb"])
    assert_equal(_best(session).path, "refine_002_001.pdb")
    assert_equal(_best(session).metrics.get("r_free"), 0.30)
    assert_equal(_best(session, "map_coeffs_mtz").path, "refine_002_001.mtz")
    assert_equal(_best(session, "map_coeffs_mtz").cycle, 3)
    # where the files the command names are not known, the unchanged
    # files are all kept, as before
    del cycles[3]["input_file_stamps"]
    assert_equal(_written(cycles, cycles[3], listed,
      session.best_files._classify_category), listed)
    # a folder the command names is not a file it names
    cycles[3]["input_file_stamps"] = {}
    session.record_decision(5, program="phenix.molprobity",
      command="phenix.molprobity output_dir=%s" % os.getcwd())
    assert_equal(session.data["cycles"][4]["input_file_stamps"], {})
  print("  PASSED")


def test_a_session_with_its_folders_read_again_is_the_same():
  """Full paths, as a client gives them: the folder of each cycle is
  saved with it, and later cycles write into the same folder.  The
  best files rebuilt from the saved session are those of the run: the
  files that later cycles wrote into a cycle's folder are not that
  cycle's."""
  print("Test: a_session_with_its_folders_read_again_is_the_same")
  with _Folder():
    session = _session()
    built, data = _absolute([BUILT, BUILT_DATA])
    first, second = _absolute(["refine_001_001.pdb", "refine_002_001.pdb"])
    _cycle(session, 1, "phenix.autobuild",
      "phenix.autobuild data=%s model=%s" % (INPUT_DATA, INPUT_MODEL),
      AUTOBUILD, _absolute(LIVE_OUTPUTS[1]))
    _cycle(session, 2, "phenix.refine", "phenix.refine %s %s" % (built, data),
      REFINE, [built, data, first, os.path.abspath("refine_001_001.mtz")])
    _cycle(session, 3, "phenix.model_vs_data",
      "phenix.model_vs_data %s %s" % (first, data),
      REPORT % ("0.3000", "0.2500", "3.00"), [first])
    _cycle(session, 4, "phenix.refine", "phenix.refine %s %s" % (first, data),
      REPORT % ("0.3600", "0.2500", "3.00"),
      [first, second, os.path.abspath("refine_002_001.mtz")])
    assert_equal(session.data["cycles"][2]["output_dir"], os.getcwd())
    live = dict((category, (entry.path, entry.cycle, entry.metrics))
                for category, entry in session.best_files.best.items())
    assert_equal(live["model"][:2], (first, 3))
    assert_equal(live["model"][2].get("r_free"), 0.30)
    session.save()
    again = AgentSession(session_dir=os.getcwd())
    again._rebuild_best_files_from_cycles()
    assert_equal(dict((category, (entry.path, entry.cycle, entry.metrics))
      for category, entry in again.best_files.best.items()), live)
    # ... and from session_tools
    from agent import session_tools
    session_tools.rebuild_best_files(again.data)
    best = again.data["best_files"]["best"]
    assert_equal((best["model"]["path"], best["model"]["cycle"]), (first, 3))
    assert_equal(best["map_coeffs_mtz"]["cycle"], 4)
  print("  PASSED")


def test_a_refined_model_found_in_the_folder_is_the_one_written():
  """A refinement that lists its data file and the model it was given,
  and not the model it wrote: the refined model is found next to the
  data file and has the metrics; the model given does not."""
  print("Test: a_refined_model_found_in_the_folder_is_the_one_written")
  with _Folder():
    session = _session()
    _autobuild(session)
    session.record_decision(2, program="phenix.refine",
      command="phenix.refine %s %s output.prefix=refine_001" % (
        BUILT, BUILT_DATA))
    for name in ("refine_001_001.pdb", "refine_001_data.mtz",
                 "refine_001_001.mtz"):
      _write(name)
    session.record_result(2, REFINE_BETTER,
      output_files=[BUILT, "refine_001_data.mtz"])
    assert_equal(os.path.basename(_best(session).path), "refine_001_001.pdb")
    assert_equal(_best(session).cycle, 2)
    assert_equal(_best(session).metrics.get("r_free"), 0.35)
    # a found file that an earlier cycle listed is not found again
    cycles = session.data["cycles"]
    assert_equal(_written(cycles, cycles[1],
      [BUILT, "refine_001_001.pdb"]), ["refine_001_001.pdb"])
    session.save()
    again = AgentSession(session_dir=os.getcwd())
    _check_rebuilt(again, "refine_001_001.pdb", 2)
    # A later refinement that lists the earlier one's data file: the
    # earlier map coefficients and model found next to it are not
    # this cycle's, in the run or in the rebuild
    _cycle(session, 3, "phenix.refine",
      "phenix.refine refine_001_001.pdb %s output.prefix=refine_002" % (
        BUILT_DATA), REPORT % ("0.3300", "0.2300", "3.00"),
      ["refine_001_data.mtz", "refine_002_001.pdb"])
    assert_equal(session.data["cycles"][2]["output_files"],
                 ["refine_001_data.mtz", "refine_002_001.pdb"])
    for each in (session, AgentSession(session_dir=os.getcwd())):
      if each is not session:
        each.data["cycles"] = session.data["cycles"]
        each._rebuild_best_files_from_cycles()
      assert_equal(os.path.basename(_best(each).path), "refine_002_001.pdb")
      assert_equal(os.path.basename(_best(each, "map_coeffs_mtz").path),
                   "refine_001_001.mtz")
      assert_equal(_best(each, "map_coeffs_mtz").cycle, 2)
  print("  PASSED")


def test_a_session_saved_before_the_records_is_read_as_before():
  """A session whose earlier cycles were saved before the records were
  made: nothing can be compared, and every listed file is kept, in the
  cycles saved and in the cycles run after."""
  print("Test: a_session_saved_before_the_records_is_read_as_before")
  with _Folder():
    session = _session()
    _autobuild(session)
    _refine(session, 2, BUILT, LIVE_OUTPUTS[2])
    for cycle in session.data["cycles"]:
      del cycle["output_file_stamps"]
      del cycle["input_file_stamps"]
    listed = [BUILT, "refine_001_001.pdb"]
    _cycle(session, 3, "phenix.model_vs_data",
      "phenix.model_vs_data refine_001_001.pdb %s" % BUILT_DATA,
      REPORT % ("0.3000", "0.2500", "3.00"), listed)
    cycles = session.data["cycles"]
    for cycle in cycles:
      assert_equal(_written(cycles, cycle, cycle["output_files"],
        session.best_files._classify_category), cycle["output_files"])
    assert_equal(_written(cycles, cycles[2], listed), listed)
    # the folder of such a cycle is searched for its files, as before
    cycles[1]["output_files"] = []
    cycles[1]["command"] = "phenix.refine"
    cycles[1]["output_dir"] = os.getcwd()
    del cycles[2]
    session._rebuild_best_files_from_cycles()
    assert_equal(_best(session).path, os.path.abspath("refine_001_001.pdb"))
    assert_equal(_best(session).cycle, 2)
  print("  PASSED")


def test_the_data_locked_for_r_free_are_the_refinement_s_own():
  """The first refinement locks the data file that carries the R-free
  flags.  When the data it was given have a name like a refinement's
  data file, and the client lists them first, the lock goes to the data
  file the refinement wrote (it went to the listed input)."""
  print("Test: the_data_locked_for_r_free_are_the_refinement_s_own")
  with _Folder():
    session = _session()
    given = _write(os.path.join("inputs", "earlier_refine_001_data.mtz"))
    session.record_decision(1, program="phenix.refine",
      command="phenix.refine %s %s" % (INPUT_MODEL, given))
    for name in ("refine_001_001.pdb", "refine_001_data.mtz"):
      _write(name)
    session.record_result(1, REFINE,
      output_files=[given, "refine_001_data.mtz", "refine_001_001.pdb"])
    assert_equal(session.data["rfree_mtz"], "refine_001_data.mtz")
    assert_equal(session.data["cycles"][0]["rfree_mtz_locked"],
                 "refine_001_data.mtz")
  print("  PASSED")


def test_a_first_cycle_that_lists_no_file_changes_nothing():
  """A cycle that lists no file (phenix.xtriage) has no record and
  needs none: the cycles after it are compared as in any session."""
  print("Test: a_first_cycle_that_lists_no_file_changes_nothing")
  with _Folder():
    session = _session()
    session.record_decision(1, program="phenix.xtriage",
      command="phenix.xtriage %s" % INPUT_DATA)
    session.record_result(1, "SUCCESS: Command completed without errors",
      output_files=[])
    assert_true("output_file_stamps" not in session.data["cycles"][0])
    _cycle(session, 2, "phenix.autobuild",
      "phenix.autobuild data=%s model=%s" % (INPUT_DATA, INPUT_MODEL),
      AUTOBUILD, LIVE_OUTPUTS[1])
    _refine(session, 3, BUILT, LIVE_OUTPUTS[2])
    assert_equal(os.path.basename(_best(session).path), "refine_001_001.pdb")
    assert_equal(_best(session).cycle, 3)
  print("  PASSED")


def test_a_file_reached_under_two_names_is_one_file():
  """The command names its model through a linked folder and the
  client lists it by its own path: it is the same file, and unchanged."""
  print("Test: a_file_reached_under_two_names_is_one_file")
  with _Folder():
    session = _session()
    earlier = _write(os.path.join("inputs", "earlier_refine_007.pdb"))
    try:
      os.symlink("inputs", "link")
    except (OSError, NotImplementedError, AttributeError):
      print("  SKIPPED (no links here)")
      return
    _cycle(session, 1, "phenix.refine", "phenix.refine %s %s" % (
      os.path.join("link", "earlier_refine_007.pdb"), INPUT_DATA), REFINE,
      [earlier, "refine_001_001.pdb"])
    assert_equal(os.path.basename(_best(session).path), "refine_001_001.pdb")
  print("  PASSED")


def test_two_files_of_one_name_in_two_folders_stay_two():
  """A second AutoBuild, started from the model of the first, lists
  both overall_best.pdb files.  The second has the metrics, in the
  run and in both rebuilds from the saved session."""
  print("Test: two_files_of_one_name_in_two_folders_stay_two")
  from agent import session_tools
  with _Folder():
    session = _session()
    _autobuild(session)
    second = os.path.join("AutoBuild_run_2_", "overall_best.pdb")
    _cycle(session, 2, "phenix.autobuild",
      "phenix.autobuild data=%s model=%s" % (BUILT_DATA, BUILT),
      REPORT % ("0.3000", "0.2400", "3.00"), [BUILT, second,
      os.path.join("AutoBuild_run_2_", "overall_best_refine_map_coeffs.mtz")])
    assert_equal(_best(session).path, second)
    session.save()
    again = AgentSession(session_dir=os.getcwd())
    _check_rebuilt(again, second, 2)
    assert_equal(_best(again).metrics.get("r_free"), 0.30)
    session_tools.rebuild_best_files(again.data)
    best = again.data["best_files"]["best"]["model"]
    assert_equal((os.path.abspath(best["path"]), best["cycle"]),
                 (os.path.abspath(second), 2))
  print("  PASSED")


def test_the_files_of_a_removed_cycle_stay_known():
  """A refinement that failed wrote the AutoBuild model again and left
  a model of its own; the next refinement lists that model before its
  own.  At a restart the failed cycle is removed
  (cleanup_failed_cycles) and the best files are rebuilt: the model of
  the good refinement is still the best one.  A cycle run after that
  lists a model that only the failed run knew: it is not that cycle's
  either."""
  print("Test: the_files_of_a_removed_cycle_stay_known")
  with _Folder():
    session = _session()
    _autobuild(session)
    session.record_decision(2, program="phenix.refine",
      command="phenix.refine %s %s" % (BUILT, BUILT_DATA))
    _write(BUILT, n_atoms=310)
    left = ["refine_001_001.pdb", os.path.join("failed", "stopped.pdb")]
    for name in left:
      _write(name)
    session.record_result(2, "FAILED: Sorry: stopped",
      output_files=[BUILT] + left)
    _refine(session, 3, BUILT, ["refine_001_001.pdb", "refine_002_001.pdb"])
    assert_equal(os.path.basename(_best(session).path), "refine_002_001.pdb")
    session.save()
    again = AgentSession(session_dir=os.getcwd())
    assert_equal(again.cleanup_failed_cycles(), 1)
    assert_equal(len(again.data["cycles"]), 2)
    assert_equal(os.path.basename(_best(again).path), "refine_002_001.pdb")
    assert_equal(_best(again).metrics.get("r_free"), 0.3679)
    # (a file that only the removed cycle listed is still a known file:
    # a rebuild does not take it, found in a folder, as a new one)
    assert_true(os.path.realpath(left[1]) in again._known_files())
    _refine(again, 3, "refine_002_001.pdb", [left[1], "refine_003_001.pdb"],
            result=REFINE_BETTER)
    assert_equal(os.path.basename(_best(again).path), "refine_003_001.pdb")
    assert_equal([os.path.basename(f) for f in
      again.data["cycles"][2]["written_files"]], ["refine_003_001.pdb"])
  print("  PASSED")


def test_a_found_file_that_is_not_the_best_has_its_record():
  """A refinement that made things worse lists only its data file; its
  model is found next to it and does not become the best model.  When
  a later refinement lists that model before its own, it is not taken
  as written by the later one."""
  print("Test: a_found_file_that_is_not_the_best_has_its_record")
  with _Folder():
    session = _session()
    _autobuild(session)
    session.record_decision(2, program="phenix.refine",
      command="phenix.refine %s %s output.prefix=refine_001" % (
        BUILT, BUILT_DATA))
    for name in ("refine_001_001.pdb", "refine_001_data.mtz"):
      _write(name)
    session.record_result(2, REPORT % ("0.4500", "0.3000", "3.00"),
      output_files=["refine_001_data.mtz"])
    assert_equal(_best(session).path, BUILT)
    cycle = session.data["cycles"][1]
    assert_true(
      os.path.realpath("refine_001_001.pdb") in cycle["output_file_stamps"])
    # (not added to the list of the cycle, as before)
    assert_equal(cycle["output_files"], ["refine_001_data.mtz"])
    _cycle(session, 3, "phenix.refine",
      "phenix.refine %s %s output.prefix=refine_002" % (BUILT, BUILT_DATA),
      REFINE_BETTER, ["refine_001_001.pdb", "refine_002_001.pdb"])
    assert_equal(os.path.basename(_best(session).path), "refine_002_001.pdb")
    assert_equal(_best(session).metrics.get("r_free"), 0.35)
  print("  PASSED")


def test_a_project_that_was_moved_is_read_as_before():
  """Kept as before: after the project folder is moved the saved paths
  lead nowhere and no record can be compared.  The files of a cycle
  are found again in its folder, as before the records were made."""
  print("Test: a_project_that_was_moved_is_read_as_before")
  with _Folder():
    os.makedirs("project")
    os.chdir("project")
    session = _session()
    for number in (1, 2):
      names = [os.path.join("sub_%02d_refine" % number, name % number)
               for name in ("refine_%03d_001.pdb", "refine_%03d_001.mtz",
                            "refine_%03d_data.mtz")]
      _cycle(session, number, "phenix.refine", "phenix.refine %s %s" % (
        INPUT_MODEL, INPUT_DATA), REFINE if number == 1 else REFINE_BETTER,
        _absolute(names))
    assert_equal(os.path.basename(_best(session).path), "refine_002_001.pdb")
    session.save()
    os.chdir("..")
    os.rename("project", "moved")
    os.chdir("moved")
    again = AgentSession(session_dir=os.getcwd())
    again._rebuild_best_files_from_cycles()
    assert_equal(os.path.realpath(_best(again).path), os.path.realpath(
      os.path.join("sub_02_refine", "refine_002_001.pdb")))
    assert_equal(_best(again).cycle, 2)
    assert_equal(os.path.basename(_best(again, "map_coeffs_mtz").path),
                 "refine_002_001.mtz")
  print("  PASSED")


def test_the_rebuild_of_a_moved_project_with_relative_paths():
  """Kept as before: the cycles list their files by paths from the
  project folder and the project is moved.  The saved full paths lead
  nowhere; session_tools.rebuild_best_files then takes the listed
  files, as before the records were made."""
  print("Test: the_rebuild_of_a_moved_project_with_relative_paths")
  from agent import session_tools
  with _Folder():
    os.makedirs("project")
    os.chdir("project")
    session = _session()
    for number in (1, 2):
      _cycle(session, number, "phenix.refine", "phenix.refine %s %s" % (
        INPUT_MODEL, INPUT_DATA), REFINE if number == 1 else REFINE_BETTER,
        [os.path.join("sub_%02d_refine" % number, name % number)
         for name in ("refine_%03d_001.pdb", "refine_%03d_data.mtz")])
    session.save()
    os.chdir("..")
    os.rename("project", "moved")
    os.chdir("moved")
    data = AgentSession(session_dir=os.getcwd()).data
    session_tools.rebuild_best_files(data)
    best = data["best_files"]["best"]["model"]
    assert_equal(os.path.realpath(best["path"]), os.path.realpath(
      os.path.join("sub_02_refine", "refine_002_001.pdb")))
    assert_equal(best["cycle"], 2)
  print("  PASSED")


def _measure(session, number, model, listed, r_free="0.2400",
             result=None):
  _cycle(session, number, "phenix.model_vs_data",
    "phenix.model_vs_data %s %s" % (model, INPUT_DATA),
    result or REPORT % (r_free, "0.2000", "3.00"), listed)


def _check_measured(session, model, r_free):
  """The model has the R-free, in the session and in the session read
  again from its file."""
  session.save()
  for one in (session, AgentSession(session_dir=os.getcwd())):
    assert_equal(os.path.realpath(_best(one).path), os.path.realpath(model))
    assert_equal(_best(one).metrics.get("r_free"), r_free)


def test_a_model_that_an_earlier_command_named_is_not_written():
  """Model A was measured by a cycle that listed no file; the
  measurement of model B lists B and A.  The R-free is B's, in either
  order of the list."""
  print("Test: a_model_that_an_earlier_command_named_is_not_written")
  a = os.path.join("first", "candidate_a.pdb")
  b = os.path.join("other", "candidate_b.pdb")
  for order in ([b, a], [a, b]):
    with _Folder():
      session = _session()
      _write(a)
      _write(b, n_atoms=310)
      _measure(session, 1, a, [], r_free="0.3700")
      _measure(session, 2, b, order)
      assert_equal(session.data["cycles"][1]["written_files"],
                   [os.path.abspath(b)])
      _check_measured(session, b, 0.24)
  # the same for a program that writes a model: a refinement of B
  # that lists A with its own model did not write A
  with _Folder():
    session = _session()
    _write(a)
    _write(b, n_atoms=310)
    _measure(session, 1, a, [], r_free="0.3700")
    refined = "refine_001_001.pdb"
    _cycle(session, 2, "phenix.refine", "phenix.refine %s %s" % (
      b, INPUT_DATA), REFINE, [a, refined])
    assert_equal(session.data["cycles"][1]["written_files"],
                 [os.path.abspath(refined)])
    _check_measured(session, refined, 0.3679)
  print("  PASSED")


def test_a_model_named_by_a_removed_cycle_is_not_written():
  """The same when the first measurement failed and its cycle was
  removed: what its command named stays known."""
  print("Test: a_model_named_by_a_removed_cycle_is_not_written")
  a = os.path.join("first", "candidate_a.pdb")
  b = os.path.join("other", "candidate_b.pdb")
  with _Folder():
    session = _session()
    _write(a)
    _write(b, n_atoms=310)
    _measure(session, 1, a, [], result="FAILED: Sorry: stopped")
    assert_equal(session.cleanup_failed_cycles(), 1)
    assert_true(
      os.path.realpath(a) in session.data["removed_cycle_file_stamps"])
    _measure(session, 1, b, [b, a])
    _check_measured(session, b, 0.24)
    refined = "refine_001_001.pdb"
    _cycle(session, 2, "phenix.refine", "phenix.refine %s %s" % (
      b, INPUT_DATA), REFINE, [a, refined])
    assert_equal(session.data["cycles"][1]["written_files"],
                 [os.path.abspath(refined)])
  print("  PASSED")


def test_a_measurement_does_not_write_a_model_seen_for_the_first_time():
  """A program that writes no file lists, with the model it was given,
  a model that no cycle named or listed before: the R-free is of the
  model it was given.  A refinement that lists such a model wrote it."""
  print("Test: a_measurement_does_not_write_a_model_seen_for_the_first_time")
  from agent.session import only_measures
  assert_true(only_measures("phenix.model_vs_data"))
  assert_true(only_measures("phenix.molprobity"))
  assert_true(not only_measures("phenix.refine"))
  assert_true(not only_measures("phenix.not_a_program"))
  assert_true(not only_measures(""))
  given = os.path.join("other", "candidate_b.pdb")
  other = os.path.join("first", "candidate_a.pdb")
  for order in ([given, other], [other, given]):
    with _Folder():
      session = _session()
      _write(given, n_atoms=310)
      _write(other)
      _measure(session, 1, given, order)
      _check_measured(session, given, 0.24)
    with _Folder():
      session = _session()
      _write(given, n_atoms=310)
      _cycle(session, 1, "phenix.refine", "phenix.refine %s %s" % (
        given, INPUT_DATA), REFINE, order)
      _check_measured(session, other, 0.3679)
  print("  PASSED")


def test_a_model_that_an_earlier_command_named_and_written_again():
  """Kept as before: a model that an earlier command named and that a
  refinement then writes again is the refinement's output."""
  print("Test: a_model_that_an_earlier_command_named_and_written_again")
  model = os.path.join("first", "candidate_a.pdb")
  with _Folder():
    session = _session()
    _write(model)
    _measure(session, 1, model, [], r_free="0.3700")
    session.record_decision(2, program="phenix.refine",
      command="phenix.refine %s %s" % (INPUT_MODEL, INPUT_DATA))
    _write(model, n_atoms=320)
    session.record_result(2, REFINE, output_files=[INPUT_MODEL, model])
    assert_equal(session.data["cycles"][1]["written_files"],
                 [os.path.abspath(model)])
    _check_measured(session, model, 0.3679)
  print("  PASSED")


def test_a_session_read_from_another_folder_is_the_same():
  """A cycle lists its model by a path from the working folder.  The
  session is read again while another folder is the current one (the
  session folder and the file are where they were): the best model is
  the same."""
  print("Test: a_session_read_from_another_folder_is_the_same")
  listed = os.path.join("sub_01_refine", "refine_001.pdb")
  with _Folder():
    session = _session()
    _cycle(session, 1, "phenix.refine", "phenix.refine %s %s" % (
      INPUT_MODEL, INPUT_DATA), REFINE, [listed])
    assert_equal(_best(session).path, listed)
    session.save()
    home = os.getcwd()
    model = os.path.abspath(listed)
    os.makedirs("elsewhere")
    os.chdir("elsewhere")
    again = AgentSession(session_dir=home)
    assert_equal(_best(again).path, model)
    assert_equal(_best(again).metrics.get("r_free"), 0.3679)
    again._rebuild_best_files_from_cycles()
    assert_equal(_best(again).path, model)
    os.chdir(home)
  print("  PASSED")


def test_the_files_of_the_last_cycles_removed_stay_known():
  """The user removes the last cycle (session_tools.remove_last_cycles),
  a refinement; its files stay on disk.  The next refinement lists the
  model of the removed one before its own: the removed model is not
  that cycle's, and the new model is the best one."""
  print("Test: the_files_of_the_last_cycles_removed_stay_known")
  from agent import session_tools
  with _Folder():
    session = _session()
    _autobuild(session)
    _refine(session, 2, BUILT, ["refine_001_001.pdb", "refine_001_001.mtz"])
    session_tools.remove_last_cycles(session.data, 1)
    assert_equal(len(session.data["cycles"]), 1)
    assert_true(os.path.realpath("refine_001_001.pdb") in
                session.data["removed_cycle_file_stamps"])
    session._rebuild_best_files_from_cycles()
    assert_equal(os.path.basename(_best(session).path),
                 os.path.basename(BUILT))
    _refine(session, 2, BUILT, ["refine_001_001.pdb", "refine_001_001.mtz",
      "refine_002_001.pdb", "refine_002_001.mtz"],
      result=REPORT % ("0.3500", "0.2400", "3.00"))
    assert_equal([os.path.basename(f) for f in
      session.data["cycles"][1]["written_files"]],
      ["refine_002_001.pdb", "refine_002_001.mtz"])
    _check_measured(session, "refine_002_001.pdb", 0.35)
  print("  PASSED")


def test_a_file_the_user_gave_is_not_a_cycle_s_on_a_reload():
  """The user gave three files in one folder; a refinement of one of
  them, then a measurement that lists it.  The folder of the
  measurement's listed file is the user's folder: when the session is
  read again, the other files there are not given the measurement's
  R-free.  The best files are those of the run."""
  print("Test: a_file_the_user_gave_is_not_a_cycle_s_on_a_reload")
  with _Folder():
    session = _session()
    given = os.path.abspath(os.path.join("inputs", "b.pdb"))
    others = [os.path.abspath(os.path.join("inputs", name))
              for name in ("a_refine_007.pdb", "start_map_coeffs.mtz")]
    for path in [given] + others:
      _write(path)
    session.data["original_files"] = [given] + others + _absolute(
      [INPUT_MODEL, INPUT_DATA])
    _cycle(session, 1, "phenix.refine", "phenix.refine %s %s" % (
      given, INPUT_DATA), REPORT % ("0.2600", "0.2200", "3.00"),
      _absolute(["refine_001_001.pdb", "refine_001_001.mtz"]))
    _measure(session, 2, given, [given])
    session.save()
    again = AgentSession(session_dir=os.getcwd())
    for category, name in (("model", "refine_001_001.pdb"),
                           ("map_coeffs_mtz", "refine_001_001.mtz")):
      for one in (session, again):
        assert_equal(os.path.basename(_best(one, category).path), name)
        assert_equal(_best(one, category).cycle, 1)
  print("  PASSED")


def test_a_measurement_whose_command_names_a_parameter_file():
  """Kept as before: phenix.molprobity params.eff, where the parameter
  file names the model.  The command does not say which model was
  measured, so the model the cycle lists has the R-free."""
  print("Test: a_measurement_whose_command_names_a_parameter_file")
  with _Folder():
    session = _session()
    model = _write("candidate.pdb")
    _write("params.eff")
    _cycle(session, 1, "phenix.molprobity", "phenix.molprobity params.eff",
      REPORT % ("0.2400", "0.2000", "3.00"), [model])
    assert_equal(session.data["cycles"][0]["written_files"],
                 [os.path.abspath(model)])
    _check_measured(session, model, 0.24)
  # the same with a listed file of no kind the tracker knows
  with _Folder():
    session = _session()
    model = _write("candidate.pdb")
    _write("params.eff")
    other = _write("map.ncs_spec")
    _cycle(session, 1, "phenix.molprobity", "phenix.molprobity params.eff",
      REPORT % ("0.2400", "0.2000", "3.00"), [model, other])
    assert_in(os.path.abspath(model),
              session.data["cycles"][0]["written_files"])
  print("  PASSED")


def test_the_files_of_a_cycle_for_the_rebuild():
  """_recorded_or_unknown: the recorded files that are there, then the
  found ones no record knows; none of those for a program that only
  measures; and all the found ones where files were recorded and none
  is there (a project that was moved, also after a later cycle recorded
  the files at their new place)."""
  print("Test: the_files_of_a_cycle_for_the_rebuild")
  with _Folder():
    here = _write("here.pdb")
    known_one = _write("known.pdb")
    new_one = _write("new.pdb")
    pick = AgentSession._recorded_or_unknown
    known = set([os.path.realpath(known_one)])
    found = [here, known_one, new_one]
    assert_equal(pick([here], found, known), [here, new_one])
    assert_equal(pick([here], found, known, add_unknown=False), [here])
    assert_equal(pick([], found, known, add_unknown=False), [])
    assert_equal(pick(["/gone/a.pdb"], found, known), [here, new_one])
    assert_equal(pick(["/gone/a.pdb"], found, known, moved=True), found)
  print("  PASSED")


def test_a_deleted_output_does_not_score_the_input_on_a_reload():
  """AutoBuild, then a refinement that lists its input model too.  The
  refined model is deleted and the session is read again: the AutoBuild
  model keeps its own cycle and R-free (the other listed file of the
  refinement is still where it was, so the project was not moved).
  After a reset of the session the files of its cycles stay known."""
  print("Test: a_deleted_output_does_not_score_the_input_on_a_reload")
  with _Folder():
    session = _session()
    built = os.path.abspath(BUILT)
    _cycle(session, 1, "phenix.autobuild", "phenix.autobuild %s %s" % (
      INPUT_MODEL, INPUT_DATA), AUTOBUILD, [built])
    refined = os.path.abspath("refine_001_001.pdb")
    _cycle(session, 2, "phenix.refine", "phenix.refine %s %s" % (
      built, INPUT_DATA), REFINE, [built, refined])
    session.save()
    os.remove(refined)
    again = AgentSession(session_dir=os.getcwd())
    assert_equal(_best(again).path, built)
    assert_equal(_best(again).cycle, 1)
    assert_equal(again.data["cycles"][1]["written_files"], [refined])
    # the rebuild used when cycles are removed gives the same
    import agent.session_tools as session_tools
    rebuilt = dict(session.data)
    session_tools.rebuild_best_files(rebuilt)
    best = rebuilt["best_files"]["best"]["model"]
    assert_equal(os.path.abspath(best["path"]), built)
    assert_equal(best["cycle"], 1)
    # a reset keeps the records of the files
    data = dict(session.data)
    session_tools.reset_session(data)
    assert_in(os.path.realpath(built), data["removed_cycle_file_stamps"])
  print("  PASSED")


def test_a_later_command_does_not_take_a_model_from_its_cycle():
  """Kept as before: a refinement wrote a model that the client did not
  list and that is found in its folder when the session is read again.
  A later command, here of a run that failed, names that model.  It is
  still the model of the cycle that wrote it, with that cycle's
  R-free."""
  print("Test: a_later_command_does_not_take_a_model_from_its_cycle")
  with _Folder():
    session = _session()
    unlisted = os.path.abspath(os.path.join("sub_01_refine", "built.pdb"))
    _cycle(session, 1, "phenix.refine", "phenix.refine %s %s" % (
      INPUT_MODEL, INPUT_DATA), REPORT % ("0.2500", "0.2100", "3.00"),
      _absolute([os.path.join("sub_01_refine", "refine_001_data.mtz")]))
    _write(unlisted, n_atoms=310)
    _cycle(session, 2, "phenix.refine", "phenix.refine %s %s" % (
      unlisted, INPUT_DATA), "FAILED: Sorry: stopped", [])
    session.save()
    again = AgentSession(session_dir=os.getcwd())
    assert_equal(os.path.realpath(_best(again).path),
                 os.path.realpath(unlisted))
    assert_equal(_best(again).cycle, 1)
    assert_equal(_best(again).metrics.get("r_free"), 0.25)
  print("  PASSED")


def test_a_file_a_command_named_is_not_a_cycle_s_on_a_reload():
  """A model that the command of a cycle names lies in the folder the
  cycle wrote into, and the cycle wrote no model.  When the session is
  read again that model, found in the folder, is not given the cycle's
  R-free."""
  print("Test: a_file_a_command_named_is_not_a_cycle_s_on_a_reload")
  with _Folder():
    session = _session()
    start = os.path.abspath(_write("start.pdb"))
    _cycle(session, 1, "phenix.refine", "phenix.refine %s %s" % (
      start, INPUT_DATA), REFINE, _absolute(["refine_001_data.mtz"]))
    assert_equal(_best(session), None)
    session.save()
    again = AgentSession(session_dir=os.getcwd())
    assert_equal(_best(again), None)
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
