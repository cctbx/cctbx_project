"""
Tests that a file with only the name of the client's ligand file is not
given as the ligand.

On the server the client's files cannot be read, so a PDB file goes
into the ligand slot of a command only if it is known to be a ligand:
by its category, or because the client's best files give it as a
ligand.  The best files were compared by the name without folders, so
with a model /models/NAD.pdb and a ligand /ligands/NAD.pdb the model
was known as a ligand too and could be given as ligand=.

A best-files entry now stands for the file whose path it is: two
paths from a root must be the same; if one of them comes without its
first folders, one must be the end of the other from a folder boundary
on.  A file that has only the name of such an entry is left out of
the ligand slot when the entry's own file is among the files.

The inputs are made-up file names and histories; no structure or
reflection file is opened.  The commands are built by the real
workflow state, the rules-only plan step and the real builder, with
the helpers of tst_ligand_in_input_model.py.

Run with: python tests/tst_ligand_slot_hint_path.py
"""

import contextlib
import io
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

# sets up the module names of this tree; a failed import fails the test
from tests import tst_ligand_in_input_model as base
from tests.tst_utils import assert_equal, assert_in
from tests.tst_utils import assert_true, assert_false

from agent import command_builder

MODEL = "/models/NAD.pdb"
LIGAND = "/ligands/NAD.pdb"
ADVICE = "Fit the ligand."


def _ligand_arguments(command):
  return [word for word in command.split() if word.startswith("ligand=")]


def test_a_model_with_the_name_of_the_ligand_is_not_the_ligand():
  """The model /models/NAD.pdb is not known as a ligand because the
  client's best files give /ligands/NAD.pdb as one."""
  for extra in ([MODEL, LIGAND], [LIGAND, MODEL]):
    for key in ("ligand", "ligand_pdb", "ligand_cif"):
      for hint in (LIGAND, [LIGAND], ["", "/elsewhere/other.pdb", LIGAND]):
        tag = "%s %s %r" % (extra, key, hint)
        command, error, log = base._built(
          ADVICE, extra, hint=hint, hint_key=key)
        assert_equal(_ligand_arguments(command), ["ligand=" + LIGAND], tag)
        assert_equal(error, None, tag)
        if key != "ligand_cif":
          # (one path in that entry is taken as it is, before the
          # slot's files are looked at, so the log line is not
          # checked for it)
          assert_in(base.LEFT_OUT + " (not known to be a ligand): "
                    + MODEL, log, tag)


def _built_with_named_file(files, hint, named, files_local=False,
                           advice=ADVICE):
  """As base._built, with the file that the reply of the language
  model names for the ligand slot given to the build step."""
  graph = base._graph_nodes()
  history = [base.XTRIAGE, base.REFINE, base.MOLPROBITY]
  all_files = base.INPUTS + list(files) + base.REFINED
  info = {"experiment_type": "xray", "input_has_ligand": True,
          "best_files": {"ligand": hint}}
  state_of_workflow = base.workflow_state.detect_workflow_state(
    history, all_files, analysis=None, directives=base.WANTS_LIGANDFIT,
    session_info=info, files_local=files_local)
  state = dict(
    available_files=all_files, history=history,
    workflow_state=state_of_workflow, directives=base.WANTS_LIGANDFIT,
    cycle_number=4, max_cycles=20, files_local=files_local,
    use_rules_only=True, experiment_type="xray", session_info=info,
    previous_attempts=[], bad_inject_params={}, attempt_number=0,
    metrics_trend={}, user_advice=advice)
  with contextlib.redirect_stdout(io.StringIO()):
    planned = graph.plan(state)
    intent = dict(planned.get("intent") or {})
    intent["files"] = dict(intent.get("files") or {}, ligand=named)
    result = graph.build(dict(planned, intent=intent))
  return result.get("command") or ""


def test_a_file_named_for_the_slot_is_held_to_the_hint_too():
  """The model is not the ligand either when the advice or the reply
  of the language model names the file: a name is looked up without
  folders, and the file listed last had it."""
  for files in ([MODEL, LIGAND], [LIGAND, MODEL]):
    for advice in ("Fit NAD.pdb into the density.",
                   "The ligand is NAD.pdb."):
      command, error, log = base._built(advice, files, hint=LIGAND)
      assert_equal(_ligand_arguments(command), ["ligand=" + LIGAND],
                   "%s %s" % (files, advice))
    for named in (LIGAND, "NAD.pdb", MODEL):
      command = _built_with_named_file(files, LIGAND, named)
      assert_equal(_ligand_arguments(command), ["ligand=" + LIGAND],
                   "%s %s" % (files, named))
  # a file that the advice names with a folder is the one meant, also
  # when the client's best ligand is another file of that name
  other = "/b/NAD.pdb"
  for files in ([LIGAND, other], [other, LIGAND]):
    for advice in ("Fit /b/NAD.pdb into the density.",
                   "Fit b/NAD.pdb into the density.",
                   "Do not use ligands/NAD.pdb. Fit b/NAD.pdb."):
      command, error, log = base._built(advice, files, hint=LIGAND)
      assert_equal(_ligand_arguments(command), ["ligand=" + other],
                   "%s %s" % (files, advice))
  # ... also when the reply names that file too.  (With the files in
  # the other order the reply's file is looked up by its name before
  # this step, and the file listed last is taken, as on the code
  # before.)
  for advice in ("Fit /b/NAD.pdb into the density.",
                 "Fit b/NAD.pdb into the density."):
    command = _built_with_named_file(
      [LIGAND, other], LIGAND, other, advice=advice)
    assert_equal(_ligand_arguments(command), ["ligand=" + other], advice)
  # control: without the hinted file among the files, the named file
  # is taken as before
  command = _built_with_named_file([MODEL], LIGAND, "NAD.pdb")
  assert_equal(_ligand_arguments(command), ["ligand=" + MODEL])
  # control: where the files are the agent's own the rule is not
  # applied (the files are read there): the hint changes nothing
  local = [_built_with_named_file([LIGAND, MODEL], hint, MODEL,
                                  files_local=True)
           for hint in (LIGAND, "/nowhere/other.pdb")]
  assert_equal(_ligand_arguments(local[0]), ["ligand=" + MODEL])
  assert_equal(local[0], local[1])


def test_the_rule_is_for_pdb_files():
  """Control: no CIF file is left out of the ligand slot by this rule,
  whatever the client's best files say of another file of its name."""
  one, other = "/a/NAD.cif", "/b/NAD.cif"
  for files in ([one, other], [other, one]):
    for advice in (ADVICE, "Fit NAD.cif into the density."):
      command, error, log = base._built(advice, files, hint=one)
      left_out = [line for line in log.splitlines()
                  if base.LEFT_OUT in line and "NAD.cif" in line]
      assert_equal(left_out, [], "%s %s" % (files, advice))
      assert_equal(len(_ligand_arguments(command)), 1, files)


def test_a_hint_that_names_no_file_of_the_session_counts_by_name():
  """Controls: when no entry of the best files stands for a file of
  the session by its path, the name decides as it did before, so that
  a path spelled in a way the comparison does not follow never leaves
  a run without its ligand."""
  # the hinted file is not among the files
  command, error, log = base._built(ADVICE, [MODEL], hint=LIGAND)
  assert_equal(_ligand_arguments(command), ["ligand=" + MODEL])
  # ... also when an entry for a file of another name stands for a
  # file of the session
  for hint in (["/missing/NAD.pdb", "/w/ATP.pdb"],
               ["/w/ATP.pdb", "/missing/NAD.pdb"]):
    command, error, log = base._built(
      ADVICE, ["/work/NAD.pdb", "/w/ATP.pdb"], hint=hint)
    assert_equal(len(_ligand_arguments(command)), 1, str(hint))
    assert_false(command_builder._misled_by_hint_name(
      "/work/NAD.pdb", hint, ["/work/NAD.pdb", "/w/ATP.pdb"]), str(hint))
  # a Windows folder in another case, a path relative to a drive's
  # working folder, a share
  for files, hint in (
      (["C:/work/ligands/NAD.pdb"], "C:/WORK/ligands/NAD.pdb"),
      (["C:/work/ligands/NAD.pdb"], "C:ligands/NAD.pdb"),
      (["//host/share/NAD.pdb"], "//HOST/share/x/../NAD.pdb")):
    command, error, log = base._built(ADVICE, files, hint=hint)
    assert_equal(_ligand_arguments(command), ["ligand=" + files[0]], hint)
    assert_equal(error, None, hint)
  # ... also for a file whose name gives it another category
  named_as_model = "/w/docked_ATP.pdb"
  command, error, log = base._built(
    ADVICE, [named_as_model], hint="/W/docked_ATP.pdb")
  assert_equal(_ligand_arguments(command), ["ligand=" + named_as_model])


def test_a_hint_still_names_its_own_file():
  """Controls: what the hint did before for a file that it names."""
  # the same path
  command, error, log = base._built(ADVICE, [LIGAND], hint=LIGAND)
  assert_equal(_ligand_arguments(command), ["ligand=" + LIGAND])
  # an entry without folders, or with only the last of them, still
  # stands for the file
  for hint in ("NAD.pdb", "ligands/NAD.pdb", "./ligands/NAD.pdb"):
    command, error, log = base._built(ADVICE, [LIGAND], hint=hint)
    assert_equal(_ligand_arguments(command), ["ligand=" + LIGAND], hint)
  # ... and an entry with more folders than the file's path has
  command, error, log = base._built(
    ADVICE, ["ligands/NAD.pdb"], hint="/w/ligands/NAD.pdb")
  assert_equal(_ligand_arguments(command), ["ligand=ligands/NAD.pdb"])
  # a file that is a ligand by its own name stays one when a hint
  # names a file of that name that is not among the files
  by_name = "/w/my_ligand.pdb"
  command, error, log = base._built(
    ADVICE, [by_name], hint="/elsewhere/my_ligand.pdb")
  assert_equal(_ligand_arguments(command), ["ligand=" + by_name])
  # ... and when that file is among them, the hinted one is taken
  other = "/elsewhere/my_ligand.pdb"
  for extra in ([by_name, other], [other, by_name]):
    command, error, log = base._built(ADVICE, extra, hint=other)
    assert_equal(_ligand_arguments(command), ["ligand=" + other],
                 str(extra))
  # a file further down with the hinted path at its end is another
  # file
  deeper = "/models/ligands/NAD.pdb"
  for extra in ([deeper, LIGAND], [LIGAND, deeper]):
    command, error, log = base._built(ADVICE, extra, hint=LIGAND)
    assert_equal(_ligand_arguments(command), ["ligand=" + LIGAND],
                 str(extra))
  # another spelling of the hinted path is still that file
  command, error, log = base._built(
    ADVICE, [LIGAND], hint="/ligands/in/../NAD.pdb")
  assert_equal(_ligand_arguments(command), ["ligand=" + LIGAND])
  # an entry that starts with "..", and a drive letter in the other
  # case, still stand for the file
  for files, hint in (
      (["/work/ligands/NAD.pdb"], "../ligands/NAD.pdb"),
      (["C:/ligands/NAD.pdb"], "c:/ligands/NAD.pdb")):
    command, error, log = base._built(ADVICE, files, hint=hint)
    assert_equal(_ligand_arguments(command), ["ligand=" + files[0]], hint)
  # the same folders on two drives are two files
  on_c, on_d = "C:/../ligands/NAD.pdb", "D:/../ligands/NAD.pdb"
  for extra in ([on_c, on_d], [on_d, on_c]):
    command, error, log = base._built(ADVICE, extra, hint=on_c)
    assert_equal(_ligand_arguments(command), ["ligand=" + on_c], str(extra))
  # no hint: neither file is known to be a ligand
  command, error, log = base._built(ADVICE, [MODEL, LIGAND])
  assert_equal(command, "")
  # an entry without folders cannot tell two files of that name apart:
  # as before, either may be the ligand
  command, error, log = base._built(ADVICE, [MODEL, LIGAND], hint="NAD.pdb")
  assert_equal(len(_ligand_arguments(command)), 1)


def _from_categories(files, categories, best_files, files_local=False):
  """The file that the ligand slot of phenix.pdbtools gets."""
  from agent.command_builder import CommandBuilder, CommandContext
  context = CommandContext.from_state({
    "session_info": {"experiment_type": "xray", "best_files": best_files},
    "directives": {}, "files_local": files_local,
    "workflow_state": {"categorized_files": categories}})
  context.log = lambda line: None
  builder = CommandBuilder()
  builder._selection_details = {}
  builder._user_notes = []
  builder._available_basenames = set(os.path.basename(f) for f in files)
  builder._available_paths = set(files)
  definition = dict(
    builder._registry.get_program("phenix.pdbtools")["inputs"]
    ["required"]["ligand"])
  return builder._find_one_file_for_slot(
    "phenix.pdbtools", "ligand", definition, files, context)


def test_an_entry_without_its_first_folders_names_its_file():
  """An entry of the best files that comes without its first folders
  stands for the file whose path ends in it, also when another file
  has the name."""
  for hint in ("ligands/NAD.pdb", "./ligands/NAD.pdb",
               "/ligands/in/../NAD.pdb"):
    for files in ([MODEL, LIGAND], [LIGAND, MODEL]):
      command, error, log = base._built(ADVICE, files, hint=hint)
      assert_equal(_ligand_arguments(command), ["ligand=" + LIGAND],
                   "%s %s" % (hint, files))


def test_the_selection_by_category_leaves_the_model_out():
  """A slot that is filled from the file categories (the ligand of
  phenix.pdbtools) does not get the model either: the categories take
  the hint by the name without folders, so both files are in the
  category "ligand"."""
  for files in ([MODEL, LIGAND], [LIGAND, MODEL]):
    categories = base.workflow_state._categorize_files(
      files, files_local=False, ligand_hints=set(["NAD.pdb"]))
    assert_equal(sorted(categories.get("ligand") or []), sorted(files))
    for best_files, expected in (
        ({"ligand": LIGAND}, [LIGAND]),
        ({"ligand_pdb": [LIGAND]}, [LIGAND]),
        # an entry without folders stands for both, as before
        ({"ligand": "NAD.pdb"}, files),
        # the hinted file is not among the files: the name decides,
        # as before
        ({"ligand": "/elsewhere/NAD.pdb"}, files)):
      found = _from_categories(files, categories, best_files)
      assert_in(found, expected, "%s %s" % (files, best_files))
    # where the files are the agent's own the rule is not used: the
    # file is the one that is taken with no entry for another file
    plain = _from_categories(files, categories, {}, files_local=True)
    assert_true(plain in files)
    for hint in (LIGAND, MODEL):
      assert_equal(
        _from_categories(files, categories, {"ligand": hint},
                         files_local=True), plain, hint)


def test_the_comparison_of_two_paths():
  """The rule itself: two paths from a root are the same; if one
  comes without its first folders, one is the end of the other from a
  folder boundary on."""
  same = command_builder._hint_names_file
  for hint, path in (
      ("/ligands/NAD.pdb", "/ligands/NAD.pdb"),
      ("NAD.pdb", "/ligands/NAD.pdb"),
      ("ligands/NAD.pdb", "/w/ligands/NAD.pdb"),
      ("/w/ligands/NAD.pdb", "ligands/NAD.pdb"),
      ("/w/./ligands//NAD.pdb", "/w/ligands/NAD.pdb"),
      ("C:\\w\\ligands\\NAD.pdb", "C:\\w\\ligands\\NAD.pdb"),
      ("ligands\\NAD.pdb", "C:\\w\\ligands\\NAD.pdb"),
      ("C:/w/ligands/NAD.pdb", "C:\\w\\ligands\\NAD.pdb"),
      # another spelling of the same path
      ("/w/in/../ligands/NAD.pdb", "/w/ligands/NAD.pdb"),
      ("/w/ligands/NAD.pdb", "/w/in/../ligands/NAD.pdb"),
      ("in/../ligands/NAD.pdb", "/w/ligands/NAD.pdb"),
      # a path that starts with "..": the folders it names are the
      # end of the file's path
      ("../ligands/NAD.pdb", "/work/ligands/NAD.pdb"),
      ("..\\..\\ligands\\NAD.pdb", "C:\\work\\ligands\\NAD.pdb"),
      # a drive letter in either case
      ("c:/ligands/NAD.pdb", "C:/ligands/NAD.pdb"),
      ("C:\\ligands\\NAD.pdb", "c:/ligands/NAD.pdb"),
      # ".." does not go above a drive or the root
      ("C:/../ligands/NAD.pdb", "C:/ligands/NAD.pdb"),
      ("/../ligands/NAD.pdb", "/ligands/NAD.pdb")):
    assert_true(same(hint, path), "%s %s" % (hint, path))
  for hint, path in (
      ("/ligands/NAD.pdb", "/models/NAD.pdb"),
      ("/w/a/NAD.pdb", "/w/b/NAD.pdb"),
      # two paths from a root: the end of one is not enough
      ("/ligands/NAD.pdb", "/models/ligands/NAD.pdb"),
      ("/models/ligands/NAD.pdb", "/ligands/NAD.pdb"),
      ("C:\\ligands\\NAD.pdb", "C:\\models\\ligands\\NAD.pdb"),
      ("/w/ligands/../models/NAD.pdb", "/w/ligands/NAD.pdb"),
      # two drives
      ("C:/../ligands/NAD.pdb", "D:/../ligands/NAD.pdb"),
      ("C:/ligands/NAD.pdb", "D:/ligands/NAD.pdb"),
      ("../models/NAD.pdb", "/work/ligands/NAD.pdb"),
      ("ligands/NAD.pdb", "/w/other_ligands/NAD.pdb"),
      ("C:\\w\\ligands\\NAD.pdb", "C:\\w\\models\\NAD.pdb"),
      ("/ligands/NAD.pdb", "/ligands/xNAD.pdb"),
      ("AD.pdb", "/ligands/NAD.pdb"),
      ("/ligands/NAD.pdb", "/ligands/nad.pdb"),
      ("", "/ligands/NAD.pdb"),
      (None, "/ligands/NAD.pdb"),
      ("/ligands/NAD.pdb", "")):
    assert_false(same(hint, path), "%s %s" % (hint, path))
  # the entries read from the best files: the three ligand entries,
  # each one name or a list
  paths = command_builder._ligand_hint_paths
  assert_equal(paths(None), [])
  assert_equal(paths({"model": "/w/m.pdb"}), [])
  assert_equal(
    sorted(paths({"ligand": "/a/L.pdb", "ligand_cif": ["", "/a/L.cif"],
                  "ligand_pdb": ["/b/L.pdb"], "model": "/w/m.pdb"})),
    ["/a/L.cif", "/a/L.pdb", "/b/L.pdb"])


def run_all_tests():
  """Run all tests in this file."""
  from tests.tst_utils import run_tests_with_fail_fast
  run_tests_with_fail_fast()


if __name__ == "__main__":
  run_all_tests()
