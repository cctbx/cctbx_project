"""
Tests that a long history command keeps its start and its end on the
way to the server.

The client sends the command of each earlier cycle (agent/api_client.py,
build_request_v2).  It cut a command to 1000 characters and kept the
start.  A prediction alone is known by the argument
predict_and_build.stop_after_predict=True, which follows the input
files: with long file paths the argument was cut off, and the server
read the run as a full predict-and-build.

Now the limit is the one knowledge/transport.yaml gives for the command
of a history entry, and a longer command keeps whole arguments from its
start and from its end, with one marker where the middle was.

No program is run; the request is built by the client's own code.

Run with: python tests/tst_history_command_cut.py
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

from tests.tst_utils import assert_equal, assert_true

# Imported here, not inside a try: a failed import must fail the test.
from agent import api_client
from agent import transport
from agent.workflow_state import _prediction_alone

OK = "SUCCESS: Command completed without errors"
FLAG = "predict_and_build.stop_after_predict=True"


def _limit():
  """The length knowledge/transport.yaml allows for a history command."""
  settings = transport.get_field_settings(
    transport.get_transport_config(), 'request', 'history.command')
  return settings['max_length']


def _predict_command(length):
  """A phenix.predict_and_build command of at least that many
  characters: input files in deep folders, then the argument that makes
  it a prediction alone."""
  parts = ["phenix.predict_and_build"]
  number = 0
  while sum(len(p) + 1 for p in parts) + len(FLAG) < length:
    number += 1
    parts.append("/data/" + "/".join(
      "project_folder_%02d" % i for i in range(6)) + "/input_%03d.fa" % number)
  parts.append(FLAG)
  return " ".join(parts)


def _sent(command):
  """The command of the one history entry of a request the client
  builds."""
  request = api_client.build_request_v2(
    files=[], cycle_number=2, log_content="",
    history=[{"cycle_number": 1, "program": "phenix.predict_and_build",
      "command": command, "result": OK}],
    session_state={})
  return request["history"][0]["command"]


def test_a_command_within_the_limit_is_sent_whole():
  """A command longer than the 1000 characters of before and within the
  limit of transport.yaml is sent as it is, its last argument too."""
  print("Test: a_command_within_the_limit_is_sent_whole")
  assert_true(_limit() > 1500, "the limit of transport.yaml: %s" % _limit())
  command = _predict_command(1500)
  assert_true(1500 <= len(command) <= _limit(), len(command))
  assert_equal(_sent(command), command)
  print("  PASSED")


def test_a_short_command_is_unchanged():
  print("Test: a_short_command_is_unchanged")
  command = "phenix.refine model.pdb data.mtz output.prefix=refine_001"
  assert_equal(_sent(command), command)
  print("  PASSED")


def test_a_long_command_keeps_its_start_and_its_end():
  """A command over the limit: the program name and the last argument
  are kept, the length is within the limit, the marker is there once,
  and every other argument sent is a whole argument of the command."""
  print("Test: a_long_command_keeps_its_start_and_its_end")
  command = _predict_command(2 * _limit())
  sent = _sent(command)
  assert_true(len(sent) <= _limit(), len(sent))
  words = sent.split()
  assert_equal(words[0], "phenix.predict_and_build")
  assert_equal(words[-1], FLAG)
  marker = api_client.COMMAND_CUT_MARKER.strip()
  assert_equal(words.count(marker), 1)
  original = set(command.split())
  for word in words:
    if word != marker:
      assert_true(word in original, "not a whole argument: %r" % word)
  # arguments from both sides of the middle
  at = words.index(marker)
  assert_true(at > 1 and at < len(words) - 2, at)
  print("  PASSED")


def test_the_marker_cannot_be_read_as_an_argument():
  """The marker is one word, with no '=', no digit, no dot (a reader
  takes a word with a dot for a file) and no path separator."""
  print("Test: the_marker_cannot_be_read_as_an_argument")
  marker = api_client.COMMAND_CUT_MARKER
  assert_equal(len(marker.split()), 1)
  assert_true(marker.startswith(" ") and marker.endswith(" "))
  assert_true("=" not in marker and "." not in marker)
  assert_true(not any(c.isdigit() for c in marker))
  assert_true("/" not in marker and "\\" not in marker)
  print("  PASSED")


def test_the_transport_sanitizer_leaves_the_sent_command():
  """What the client sends is within the limit the transport layer
  applies afterwards (sanitize_request), so nothing more is cut."""
  print("Test: the_transport_sanitizer_leaves_the_sent_command")
  sent = _sent(_predict_command(3 * _limit()))
  again = transport.sanitize_request(
    {"history": [{"command": sent}]})["history"][0]["command"]
  assert_equal(again, sent)
  assert_true(sent.endswith(FLAG))
  print("  PASSED")


def test_the_server_reads_the_sent_command_as_a_prediction_alone():
  """The server's reader of the command (workflow_state) finds the
  argument in what is sent, for a command within the limit and for one
  over it; a full run of the same length is still a full run."""
  print("Test: the_server_reads_the_sent_command_as_a_prediction_alone")
  for length in (1500, 2 * _limit()):
    command = _predict_command(length)
    assert_true(_prediction_alone(_sent(command).lower()), length)
    full = command[:-len(FLAG)] + "predict_and_build.resolution=3"
    assert_true(not _prediction_alone(_sent(full).lower()), length)
  print("  PASSED")


def test_one_argument_longer_than_the_limit():
  """A command that is one unbroken word longer than the limit, and one
  whose first argument is: within the limit, and no part of a word."""
  print("Test: one_argument_longer_than_the_limit")
  marker = api_client.COMMAND_CUT_MARKER.strip()
  word = "x" * (2 * _limit())
  assert_equal(_sent(word), marker)
  sent = _sent("phenix.refine " + word + " model.pdb")
  assert_true(len(sent) <= _limit(), len(sent))
  assert_equal(sent.split(), ["phenix.refine", marker, "model.pdb"])
  print("  PASSED")


def test_a_command_that_is_not_a_text():
  """As before: no command gives an empty text."""
  print("Test: a_command_that_is_not_a_text")
  assert_equal(_sent(None), "")
  assert_equal(_sent(""), "")
  print("  PASSED")


def test_tabs_and_control_characters_are_cleaned_before_the_cut():
  """The cleaning of before (tabs to spaces, control characters out)
  is applied to the whole command, then the cut."""
  print("Test: tabs_and_control_characters_are_cleaned_before_the_cut")
  command = _predict_command(2 * _limit()).replace(
    " /data", "\t/data", 3) + "\x07"
  sent = _sent(command)
  assert_true("\t" not in sent and "\x07" not in sent)
  assert_true(len(sent) <= _limit(), len(sent))
  assert_equal(sent.split()[-1], FLAG)
  print("  PASSED")


def test_an_argument_in_quotes_is_kept_whole_or_left_out():
  """Paths with a blank are in double or single quotes, or have a
  backslash before the blank: each is one argument.  No part of one is
  sent, wherever the cut falls.  A full run whose file name holds the
  words of the stop argument is still a full run (a part of that name
  was read as the argument): in quotes of either kind, with a quote
  character after a backslash inside it, with a no-break space, which
  is no separator, before the words, and with a line end after a
  backslash, bare or inside double quotes."""
  print("Test: an_argument_in_quotes_is_kept_whole_or_left_out")
  import shlex
  marker = api_client.COMMAND_CUT_MARKER.strip()
  for shift, path in [(shift, path) for shift in range(40) for path in (
      '"/data/My Project Files/run %s/input_%03d.fa"',
      "'/data/My Project Files/run %s/input_%03d.fa'",
      "/data/My\\ Project\\ Files/run\\ %s/input_%03d.fa")]:
    paths = [path % ("x" * shift, i) for i in range(60)]
    command = " ".join(["phenix.predict_and_build"] + paths + [FLAG])
    assert_true(len(command) > _limit())
    sent = _sent(command)
    assert_true(len(sent) <= _limit(), len(sent))
    original = set(shlex.split(command))
    words = shlex.split(sent)
    assert_equal(words[0], "phenix.predict_and_build")
    assert_equal(words[-1], FLAG)
    for word in words:
      if word != marker:
        assert_true(word in original, "not a whole argument: %r" % word)
  folders = "segment/" * 150
  start = ("phenix.predict_and_build input_files.xray_data_file=/data/%s"
           "first.mtz input_files.seq_file=" % folders)
  for name in ('"/data/%sa stop_after_predict=True b/input.fa"',
               "'/data/%sa stop_after_predict=True b/input.fa'",
               '"/data/%sa\\" stop_after_predict=True b/input.fa"',
               "/data/%sa\u00a0stop_after_predict=True",
               "/data/%sa\\\nstop_after_predict=True",
               '"/data/%sa\\\nstop_after_predict=True b/input.fa"'):
    full = start + name % folders
    assert_true(len(full) > _limit())
    assert_true(not _prediction_alone(full.lower()))
    assert_true(not _prediction_alone(_sent(full).lower()), _sent(full))
  print("  PASSED")


def test_blanks_at_the_end_do_not_take_the_place_of_the_last_argument():
  print("Test: blanks_at_the_end_do_not_take_the_place_of_the_last_argument")
  command = _predict_command(1700)
  assert_true(len(command) <= _limit())
  sent = _sent(command + " " * 1200)
  assert_equal(sent.split()[-1], FLAG)
  assert_equal(sent, command)
  print("  PASSED")


def test_blanks_that_belong_to_an_argument_are_kept():
  """Only the separators around a command are dropped.  A blank after
  a backslash at the end is part of the last argument, and a no-break
  space is no separator: with it the last word is not the stop
  argument, and it must not become that argument on the way."""
  print("Test: blanks_that_belong_to_an_argument_are_kept")
  import shlex
  long_word = "x" * (_limit() + 100)
  sent = _sent("  phenix.refine %s model.pdb\\   " % long_word)
  assert_true(len(sent) <= _limit(), len(sent))
  assert_equal(shlex.split(sent)[-1], "model.pdb ")
  assert_equal(shlex.split(sent)[0], "phenix.refine")
  command = _predict_command(_limit() + 500) + "\u00a0"
  assert_true(not _prediction_alone(command.lower()))
  assert_true(not _prediction_alone(_sent(command).lower()), _sent(command))
  assert_true(len(_sent(command)) <= _limit())
  # blanks alone are nothing to send
  assert_equal(_sent(" " * (_limit() + 10)), "")
  print("  PASSED")


def test_a_command_of_short_words_stays_within_the_limit():
  """The marker counts in the length: a command of short words has
  nothing to spare at the cut."""
  print("Test: a_command_of_short_words_stays_within_the_limit")
  for word in ("a", "ab", "abc"):
    sent = _sent("phenix.refine " + (word + " ") * _limit() + FLAG)
    assert_true(_limit() - 4 <= len(sent) <= _limit(), len(sent))
    assert_equal(sent.split()[-1], FLAG)
  print("  PASSED")


def test_the_limit_is_the_one_of_the_configuration():
  """The cut follows the length the transport configuration gives;
  with none the command is sent whole; with one too short for the
  marker nothing is sent (no part of an argument)."""
  print("Test: the_limit_is_the_one_of_the_configuration")
  command = _predict_command(400)
  real = api_client.get_transport_config
  def configured(settings):
    return lambda: {"fields": {"request": {"history": {
      "item_fields": {"command": settings}}}}}
  try:
    api_client.get_transport_config = configured({"max_length": 100})
    sent = _sent(command)
    assert_true(len(sent) <= 100, len(sent))
    assert_equal(sent.split()[0], "phenix.predict_and_build")
    assert_equal(sent.split()[-1], FLAG)
    api_client.get_transport_config = configured({})
    assert_equal(_sent(command), command)
    for short in (0, len(api_client.COMMAND_CUT_MARKER)):
      api_client.get_transport_config = configured({"max_length": short})
      assert_equal(_sent(command), "")
  finally:
    api_client.get_transport_config = real
  print("  PASSED")


def test_a_program_named_in_a_path_has_not_run():
  """The check that the program of a stop request has run
  (graph_nodes._program_ran_in_history) reads the program of each
  cycle and the first word of its command.  A folder named after the
  awaited program is no run of it, wherever it stands in the command: a
  command of 1001 to 2000 characters is now sent whole, so such a name
  after character 1000 reaches the check."""
  print("Test: a_program_named_in_a_path_has_not_run")
  from agent.graph_nodes import _program_ran_in_history
  for depth in (2, 240):
    command = ("phenix.refine " + "/deep" * depth
               + "/ligandfit_reference/model.pdb data.mtz"
               " output.prefix=refine_003")
    assert_true(len(command) <= _limit())
    request = api_client.build_request_v2(
      files=[], cycle_number=2, log_content="",
      history=[{"cycle_number": 1, "program": "phenix.refine",
        "command": command, "result": OK}],
      session_state={})
    history = request["history"]
    assert_true("ligandfit" in history[0]["command"])
    assert_true(not _program_ran_in_history("phenix.ligandfit", history))
    assert_true(not _program_ran_in_history("ligandfit", history))
    assert_true(_program_ran_in_history("phenix.refine", history))
    assert_true(_program_ran_in_history("refine", history))
  # a cycle recorded with its command only, or with the program only
  for entry in ({"program": "unknown",
                 "command": "/opt/bin/phenix.ligandfit model.pdb"},
                {"program": "unknown",
                 "command": "/opt/My\\ Tools/phenix.ligandfit model.pdb"},
                {"program": "unknown",
                 "command": '"/opt/My Tools/phenix.ligandfit" model.pdb'},
                {"program": "unknown",
                 "command": "C:\\phenix\\bin\\phenix.ligandfit model.pdb"},
                {"program": "", "command": "phenix.ligandfit model.pdb"},
                {"program": "phenix.ligandfit", "command": ""},
                {"program": "PHENIX.LigandFit"}):
    assert_true(_program_ran_in_history("phenix.ligandfit", [entry]), entry)
  assert_true(not _program_ran_in_history("phenix.ligandfit", []))
  assert_true(not _program_ran_in_history(
    "phenix.ligandfit", ["phenix.ligandfit", None, {}]))
  print("  PASSED")


def run_all_tests():
  """Run all tests with fail-fast behavior (cctbx style)."""
  from tests.tst_utils import run_tests_with_fail_fast
  run_tests_with_fail_fast()


if __name__ == "__main__":
  run_all_tests()
