import os
import tempfile
from io import StringIO
from libtbx.utils import Sorry
from mmtbx import hydrogens
from mmtbx.regression import tst_clashscore2_model_entry as t
from mmtbx.validation import clashscore2
import mmtbx.validation.molprobity

'''
With mmtbx.hydrogens.USE_OLD_REDUCE = False, what MolProbity and the model
statistics do when a part of the clash analysis fails. An error of probe2,
in scoring or in the text of the Probe file, reaches the caller as it is,
and a Probe file that was there keeps its bytes. Only when reduce2 cannot
place the H is there no score: MolProbity then has no clashes object, and
its report, its multi-criterion view and its Coot script are still made.
The Probe file of a run without failure: tst_clashscore2_model_entry_3.py.
Two processes: tst_clashscore2_model_entry_9.py.
'''

class raw_run(object):
  """probe2's run for the raw text (output.format=raw) replaced: an error,
  or a given second value in place of the text. The formats, in order."""
  def __init__(self, error=None, text=None):
    self.error, self.text = error, text
  def __enter__(self):
    self.saved = clashscore2.probe2.Program.run
    self.formats = []
    def run(program, *args, **kwds):
      self.formats.append(program.params.output.format)
      if program.params.output.format != "raw":
        return self.saved(program, *args, **kwds)
      if self.error is not None: raise Sorry(self.error)
      return None, self.text
    clashscore2.probe2.Program.run = run
    return self
  def __exit__(self, *args):
    clashscore2.probe2.Program.run = self.saved

def molprobity(model, file_name, keep_hydrogens=False):
  return mmtbx.validation.molprobity.molprobity(model=model,
    keep_hydrogens=keep_hydrogens, flags=t.no_flips(),
    save_probe_unformatted_file=file_name)

def planted(tmp):
  file_name = os.path.join(tmp, "there_before.txt")
  with open(file_name, "w") as f:
    f.write("sentinel")
  return file_name

def content(file_name):
  with open(file_name) as f:
    return f.read()

def test_probe_file_failure():
  """the raw run of probe2 fails: its error, and the file that was there is
  as it was; no text, or bytes: Sorry before the file is opened, after one
  raw run; an empty text is a text and is written"""
  with tempfile.TemporaryDirectory() as tmp:
    file_name = planted(tmp)
    with t.flag_off(), raw_run(error="raw run failed") as spy:
      try:
        molprobity(t.model_from_str(t.models[0][1]), file_name)
      except Sorry as e:
        assert str(e) == "raw run failed", str(e)
      else:
        raise AssertionError("the error of the raw run is lost")
    assert spy.formats.count("raw") == 1, spy.formats
    assert content(file_name) == "sentinel"
    for no_text in (None, b"raw"):
      with t.flag_off(), raw_run(text=no_text) as spy:
        try:
          molprobity(t.model_from_str(t.models[0][1]), file_name)
        except Sorry as e:
          assert "Probe file" in str(e), (no_text, str(e))
        else:
          raise AssertionError("no error without the text")
      assert spy.formats.count("raw") == 1, (no_text, spy.formats)
      assert content(file_name) == "sentinel", no_text
    with t.flag_off(), raw_run(text=""):
      result = molprobity(t.model_from_str(t.models[0][1]), file_name)
    assert content(file_name) == ""
    assert result.clashes.probe_file == file_name
    assert len(result.clashes.results) == 1

# SER with its HG, and UNL: the model has an H with its bond, so its H are
# kept, none is placed and none is left out
serine_og = ("ATOM     10  OG  SER A   2      11.800  12.950   9.000  1.00 "
  "10.00           O\n")
assert t.pdb_str.count(serine_og) == 1
text_with_one_h = t.pdb_str.replace(serine_og, serine_og +
  "ATOM     16  HG  SER A   2      12.340  13.113   9.623  1.00 10.00"
  "           H\n") + t.unl + "END\n"

class probe2_stops(object):
  """every run of probe2 replaced by an error, for the time of the block"""
  error = "probe2 stops here"
  def __enter__(self):
    self.saved = clashscore2.probe2.Program.run
    def run(program, *args, **kwds):
      raise Sorry(self.error)
    clashscore2.probe2.Program.run = run
    return self
  def __exit__(self, *args):
    clashscore2.probe2.Program.run = self.saved

def test_probe2_error_is_not_no_score():
  """probe2 stops: its error from the entry, from the statistics and from
  MolProbity, and not 'no score'"""
  model = t.model_from_str(text_with_one_h)
  with tempfile.TemporaryDirectory() as tmp:
    file_name = planted(tmp)
    calls = (
      lambda: clashscore2.clashscore2_of_model(model),
      lambda: model.geometry_statistics(use_hydrogens=True, fast_clash=False,
        condensed_probe=False).clash(),
      lambda: molprobity(model, file_name, keep_hydrogens=True))
    for i, call in enumerate(calls):
      with t.flag_off() as spy, probe2_stops():
        try:
          call()
        except Sorry as e:
          assert str(e) == probe2_stops.error, (i, str(e))
        else:
          raise AssertionError("call %d: the error of probe2 is lost" % i)
      assert spy.calls == [], (i, spy.calls)
    assert content(file_name) == "sentinel"
  # parameters that do not go together are an error too, not 'no score'
  with t.flag_off():
    try:
      t.model_from_str(t.models[0][1]).geometry_statistics(fast_clash=True,
        condensed_probe=False).clash()
    except Sorry as e:
      assert "Incompatible parameters" in str(e), str(e)
    else:
      raise AssertionError("fast without condensed gave a result")

def test_no_placement_molprobity():
  """reduce2 cannot place the H: one attempt, no score and no clashes
  object; the file that was there stays; report, multi-criterion view and
  Coot script are made (Coot: an empty list, no dot file)"""
  saved = hydrogens.place_and_optimize_hydrogens
  attempts = []
  def stop(*args, **kwds):
    attempts.append(1)
    raise Sorry("no H")
  with tempfile.TemporaryDirectory() as tmp:
    file_name = planted(tmp)
    with t.flag_off() as spy:
      try:
        hydrogens.place_and_optimize_hydrogens = stop
        result = molprobity(t.model_from_str(t.models[0][1]), file_name)
      finally:
        hydrogens.place_and_optimize_hydrogens = saved
    assert spy.calls == [], spy.calls
    assert len(attempts) == 1, attempts
    assert result.clashscore() is None and result.clashes is None
    assert content(file_name) == "sentinel"
    out = StringIO()
    result.show(out=out)
    assert "Ramachandran" in out.getvalue()
    assert result.as_multi_criterion_view() is not None
    script = os.path.join(tmp, "coot.py")
    result.write_coot_script(script)
    text = content(script)
    assert "data['probe'] = []\n" in text
    assert 'handle_read_draw_probe_dots_unformatted("' not in text
    assert "coot_molprobity_todo_list_gui(data=data)" in text

if __name__ == "__main__":
  if t.data_available(validation=True):
    test_probe_file_failure()
    test_probe2_error_is_not_no_score()
    test_no_placement_molprobity()
    print("OK")
