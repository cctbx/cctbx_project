"""
The rebuild plan is not chosen when the directives skip its program.

Fault: plan_generator._build_context set wants_rebuild when one of the
rebuild words was anywhere in the advice.  The processed advice of a request
for two refinements ended with "Do not run autobuilding, ligand fitting, MR
..." (or "Do not run MR, model building, ligand fitting ..."), the
directives had phenix.autobuild in skip_programs, and the plan chosen was
"Refine and rebuild existing model" with a "Rebuild model with autobuild"
stage, announced together with "[Plan Conflict] User skips
phenix.autobuild, but the plan requires it".

Now (plan_generator.rebuild_program_is_skipped): the rebuild words are
found as before, but no rebuild is wanted when the directives skip
phenix.autobuild.  The model is taken as placed as before.

Without that entry the same plan was still chosen.  Advice read without
a language model has none for the first of the two texts below ("Do not
run MR, model building, ..."); for the second ("Do not run
autobuilding, ...") that reading writes the entry.  Now a rebuild word
that the words right before it reject (intent_classifier.rejected_at:
"do not run autobuilding", "without rebuilding", "do not run MR or
model building") asks for no rebuild; a text asks for one if it has a
rebuild word that is not rejected.  The model is taken as placed as
before.

The two advice texts and the directives below are those of two live runs.
"""

import contextlib
import importlib
import sys
import traceback
import types

_CLASSIFIER = ("libtbx.langchain.agent.intent_classifier",
               "agent.intent_classifier")
_PLAN_GENERATOR = ("libtbx.langchain.agent.plan_generator",
                   "agent.plan_generator")


@contextlib.contextmanager
def _the_real_classifier():
  """Each test runs, and the plan generator is imported, with the
  real intent classifier under both of its names.  In a run of the
  whole suite, test files that ran before this one
  (tst_after_program_fill_from_raw.py is one) have left a stand-in
  for it in sys.modules; the reader of the directives then finds no
  classifier, reads no intent, and gives no stop, and a test here
  would pass or fail for that and not for the code.  A plan
  generator that was imported before (it keeps the rule for a
  rejection that it found when it was imported) is given the real
  one.  What was there is put back afterwards."""
  before = dict((name, sys.modules.get(name)) for name in _CLASSIFIER)
  rules = []
  # (an import also names the module in its package: what the package
  # had under that name is put back too, and nothing is left there
  # if it had nothing or was not imported yet)
  nothing = object()

  def package_of(name):
    return sys.modules.get(name.rpartition(".")[0])
  named = dict(
    (name, getattr(package_of(name), "intent_classifier", nothing))
    for name in _CLASSIFIER)
  for name in _CLASSIFIER:
    sys.modules.pop(name, None)
  try:
    real = None
    for name in _CLASSIFIER:
      try:
        real = importlib.import_module(name)
        break
      except ImportError:
        pass
    assert real is not None and hasattr(real, "rejected_at"), real
    # under both names, and in each package that is imported: a
    # reader that takes the classifier from its package ("from
    # agent import intent_classifier") gets the real one too
    for name in _CLASSIFIER:
      sys.modules[name] = real
      if package_of(name) is not None:
        package_of(name).intent_classifier = real
    for name in _CLASSIFIER:
      assert sys.modules[name] is real, name
      package = package_of(name)
      assert package is None or package.intent_classifier is real, name
    for name in _PLAN_GENERATOR:
      generator = sys.modules.get(name)
      if hasattr(generator, "rejected_at") and not any(
          generator is other for other, rule in rules):
        rules.append((generator, generator.rejected_at))
        generator.rejected_at = real.rejected_at
    yield
  finally:
    for generator, rule in rules:
      generator.rejected_at = rule
    for name in _CLASSIFIER:
      if before[name] is None:
        sys.modules.pop(name, None)
      else:
        sys.modules[name] = before[name]
    for name in _CLASSIFIER:
      package = package_of(name)
      if package is None:
        continue
      if named[name] is nothing:
        if hasattr(package, "intent_classifier"):
          delattr(package, "intent_classifier")
      else:
        package.intent_classifier = named[name]


# (the plan generator takes the rule for a rejection from the
# classifier when it is first imported)
with _the_real_classifier():
  try:
    from libtbx.langchain.agent import plan_generator
  except ImportError:
    from agent import plan_generator

# Processed advice of live run 1 (special instructions and stop condition)
ADVICE_MODEL_BUILDING = """3. **Primary Goal**: Run two sequential rounds of reciprocal-space refinement with phenix.refine:
   - **Refinement 1**: Refine placed_model.pdb against beta_blip_P3221.mtz.
   - **Refinement 2**: After refinement 1 finishes, take its output model (e.g., the refined PDB from run 1) and refine it against second_data.mtz.

6. **Special Instructions**:
   - The two refinements must run in order. The second must use the refined model output from the first, not the original placed_model.pdb.
   - Do not run MR, model building, ligand fitting or other steps beyond these two refinements.

7. **Stop Condition**: None"""

# Processed advice of live run 2
ADVICE_AUTOBUILDING = """3. **Primary Goal**: Run two sequential reciprocal-space refinements (phenix.refine):
   - **Refinement 1**: Refine placed_model.pdb against beta_blip_P3221.mtz.
   - **Refinement 2**: After refinement 1 finishes, take its output model and refine it again against second_data.mtz.

6. **Special Instructions**:
   - The two refinements must run in strict order.
   - Do not run autobuilding, ligand fitting, MR, validation-only steps, or any other extra programs.

7. **Stop Condition**: None"""

DIRECTIVES_SKIP = {
  "stop_conditions": {"max_refine_cycles": 2},
  "file_preferences": {"model": "placed_model.pdb",
    "data_mtz": "beta_blip_P3221.mtz"},
  "workflow_preferences": {"model_is_placed": True,
    "skip_programs": ["phenix.phaser", "phenix.autobuild",
      "phenix.ligandfit"]},
  "constraints": [
    "Run two refinements in order with phenix.refine.",
    "Stop after the second refinement; do not run any further steps."],
}

DIRECTIVES_PLAIN = {
  "workflow_preferences": {"model_is_placed": True},
  "constraints": [],
}

FILES = ["placed_model.pdb", "beta_blip_P3221.mtz", "second_data.mtz"]

def test_the_real_classifier_is_the_one_that_is_read():
  """In every test here the classifier is the real one, whichever
  way a reader takes it: by one of its two names in sys.modules, or
  from one of its two packages ("from agent import
  intent_classifier").  A stand-in that another test file left
  under either name, or in either package, is not read; it is back
  afterwards.  (A package that is not imported in this run is stood
  in for, so that both are tried in every run.)"""
  parents = [name.rpartition(".")[0] for name in _CLASSIFIER]

  def found():
    return [sys.modules.get(name) for name in _CLASSIFIER] + [
      getattr(sys.modules.get(parent), "intent_classifier", None)
      for parent in parents]
  with _the_real_classifier():
    real = sys.modules[_CLASSIFIER[0]]
  assert hasattr(real, "rejected_at")
  kept = found()
  made = [parent for parent in parents if parent not in sys.modules]
  stand_in = types.ModuleType("stand_in")
  try:
    for parent in made:
      sys.modules[parent] = types.ModuleType(parent)
    # a stand-in under both names and in both packages
    for name, parent in zip(_CLASSIFIER, parents):
      sys.modules[name] = stand_in
      sys.modules[parent].intent_classifier = stand_in
    left = found()
    assert all(m is stand_in for m in left), left
    with _the_real_classifier():
      inside = found()
    assert all(m is inside[0] for m in inside), inside
    assert hasattr(inside[0], "rejected_at"), inside
    after = found()
    assert all(m is stand_in for m in after), after
  finally:
    for name, parent, module, attribute in zip(
        _CLASSIFIER, parents, kept[:2], kept[2:]):
      if module is None:
        sys.modules.pop(name, None)
      else:
        sys.modules[name] = module
      if parent in made:
        sys.modules.pop(parent, None)
      elif attribute is None:
        if hasattr(sys.modules[parent], "intent_classifier"):
          delattr(sys.modules[parent], "intent_classifier")
      else:
        sys.modules[parent].intent_classifier = attribute
  assert all(a is b for a, b in zip(found(), kept)), (found(), kept)
  assert not any(parent in sys.modules for parent in made), made


def test_skip_programs():
  f = plan_generator.rebuild_program_is_skipped
  assert f(DIRECTIVES_SKIP) is True
  assert f({"workflow_preferences": {
    "skip_programs": ["PHENIX.AutoBuild "]}}) is True
  assert f(DIRECTIVES_PLAIN) is False
  assert f({"workflow_preferences": {
    "skip_programs": ["phenix.phaser"]}}) is False
  assert f({"workflow_preferences": {"skip_programs": None}}) is False
  assert f({"workflow_preferences": None}) is False
  assert f({}) is False
  assert f(None) is False


def _context(advice, directives):
  return plan_generator._build_context(
    user_advice = advice, available_files = FILES,
    directives = directives)


def test_context_of_the_live_runs():
  """With the directives of the runs no rebuild is wanted; the model is
  still taken as placed."""
  for advice in (ADVICE_MODEL_BUILDING, ADVICE_AUTOBUILDING):
    ctx = _context(advice, DIRECTIVES_SKIP)
    assert ctx["wants_rebuild"] is False, advice[-120:]
    assert ctx["model_is_placed"] is True


def test_context_without_skip_is_as_before():
  """Without phenix.autobuild in skip_programs a rebuild word asks for
  the rebuild, in the advice or in a constraint, as before the change."""
  for text in ("Improve this model by refinement and rebuilding.",
      "Refine, then autobuild.", "Do model building after refinement."):
    ctx = _context(text, DIRECTIVES_PLAIN)
    assert ctx["wants_rebuild"] is True, text
    assert ctx["model_is_placed"] is True, text
    ctx = _context("Refine.", {"constraints": [text]})
    assert ctx["wants_rebuild"] is True, text
    # another program in the skip list changes nothing
    ctx = _context(text, {"workflow_preferences": {
      "skip_programs": ["phenix.phaser"]}})
    assert ctx["wants_rebuild"] is True, text
  ctx = _context("Refine the model.", DIRECTIVES_PLAIN)
  assert ctx["wants_rebuild"] is False


def test_context_skip_in_a_constraint():
  """The skip entry also decides for a rebuild word in a constraint."""
  directives = {
    "workflow_preferences": {"skip_programs": ["phenix.autobuild"]},
    "constraints": ["Do not run autobuilding or ligand fitting."]}
  ctx = _context("Refine twice.", directives)
  assert ctx["wants_rebuild"] is False
  assert ctx["model_is_placed"] is True


def test_rejected_rebuild_leaves_placement_as_before():
  """With the rebuild program skipped, a rebuild word still says that the
  model is placed, as before the change; only the rebuild is not wanted.
  Without the skip entry the same placement, and the rebuild if one of
  the rebuild words is not rejected."""
  skip = {"workflow_preferences": {"skip_programs": ["phenix.autobuild"]}}
  for advice, asked in (
      ("Solve by molecular replacement with phaser. "
       "Do not run autobuilding.", False),
      ("My model is already placed. Rebuild it but skip autobuild.", True),
      ("Refine with ordered solvent and rebuild; do not run autobuild.",
       True),
      ("Do not run MR or autobuilding.", False)):
    ctx = _context(advice, skip)
    assert ctx["wants_rebuild"] is False, (advice, ctx)
    assert ctx["model_is_placed"] is True, (advice, ctx)
    ctx = _context(advice, DIRECTIVES_PLAIN)
    assert ctx["wants_rebuild"] is asked, (advice, ctx)
    assert ctx["model_is_placed"] is True, (advice, ctx)


# Texts whose rebuild words are all rejected by the words before them
REJECTED = (
  "Do not run autobuilding.",
  "Refine the model. Don't rebuild.",
  "Refine the model without rebuilding.",
  "No model building.",
  "Skip the rebuild.",
  "Never run autobuild.",
  "Do not use auto-build.",
  # rebuild words that overlap are one mention, read from its start
  "Avoid model rebuilding.",
  "Do not rebuild the model.",
  "Refine twice, without any re-build of the model.",
  # one of a list joined by "or"
  "Do not run MR or autobuilding.",
  "Do not run MR, model building, ligand fitting or other steps.",
  # each mention rejected
  "No rebuilding. Refine only; do not run autobuild.",
  # "only" in a listed thing, not right after the rejecting word
  "Do not use the only template or autobuild.",
)

# Texts with a rebuild word that is not rejected
ASKED = (
  "Rebuild the model.",
  "Refine, then autobuild.",
  "Do model building after refinement.",
  "Do not skip the rebuild.",
  "No ligand is present. Rebuild the model.",
  "Do not run autobuild. Rebuild by hand-picked model building.",
  "Rebuild it but skip autobuild.",
  # words between the rejecting word and the rebuild word: not seen
  "There is no need to run autobuild.",
)

# Texts that ask for the rebuild with more ("do not just", "don't
# only", "never just"): the rebuild is not rejected
ASKED_WITH_MORE = (
  "Do not just run AutoBuild. Refine the result too.",
  "Don't only rebuild the model; fit the ligand as well.",
  "Never just run autobuild: validate afterwards.",
  "Do not just do model building or refinement.",
)


def test_a_rejected_rebuild_word_asks_for_no_rebuild():
  """Without a skip entry: a text whose rebuild words are all rejected
  asks for no rebuild, in the advice or in a constraint; the model is
  taken as placed as before.  One rebuild word that is not rejected asks
  for the rebuild."""
  for directives in (DIRECTIVES_PLAIN, {}, None):
    for text in REJECTED:
      ctx = _context(text, directives)
      assert ctx["wants_rebuild"] is False, (text, directives)
      assert ctx["model_is_placed"] is True, (text, directives)
    for text in ASKED:
      ctx = _context(text, directives)
      assert ctx["wants_rebuild"] is True, (text, directives)
      assert ctx["model_is_placed"] is True, (text, directives)
  # in a constraint
  for text in REJECTED:
    ctx = _context("Refine.", {"constraints": [text]})
    assert ctx["wants_rebuild"] is False, text
    assert ctx["model_is_placed"] is True, text
  for text in ASKED:
    ctx = _context("Refine.", {"constraints": [text]})
    assert ctx["wants_rebuild"] is True, text
  # ... where nothing else says that the model is placed, too
  assert _context("Use these files.", {})["model_is_placed"] is False
  for directives in (None, {"constraints": ["Do not run autobuilding."]}):
    ctx = _context("Use these files." if directives
                   else "Do not run autobuilding.", directives)
    assert ctx["wants_rebuild"] is False, directives
    assert ctx["model_is_placed"] is True, directives
  # any constraint can ask, whatever stands before it
  ctx = _context("Refine.", {"constraints": [
    "Do not run autobuilding.", 7, "Rebuild the model after refinement."]})
  assert ctx["wants_rebuild"] is True, ctx
  # upper case is read as lower case
  ctx = _context("DO NOT RUN AUTOBUILDING.", None)
  assert ctx["wants_rebuild"] is False and ctx["model_is_placed"] is True
  # the skip entry still decides for a rebuild word that is not rejected
  skip = {"workflow_preferences": {"skip_programs": ["phenix.autobuild"]}}
  for text in ASKED:
    assert _context(text, skip)["wants_rebuild"] is False, text
    ctx = _context("Refine.", dict(skip, constraints=[text]))
    assert ctx["wants_rebuild"] is False, text


def test_a_rebuild_asked_for_with_more_is_asked_for():
  """"Do not just run AutoBuild. Refine the result too." asks for
  the rebuild and for more: it rejects nothing.  (The rule for a
  rejection took "do not just run" for "do not run", and the plan
  had no rebuild stage.)  In the advice, in a constraint, and in
  the plan's stages.  "Without rebuilding" rejects the rebuild
  whatever stands before it; that "do not stop without rebuilding"
  asks for it is not read (a stated limit)."""
  try:
    from libtbx.langchain.agent import directive_extractor
  except ImportError:
    from agent import directive_extractor

  def plan_of(text):
    plan = plan_generator.generate_plan(
      user_advice = text, available_files = FILES,
      directives = directive_extractor.extract_directives_simple(text),
      cycle_number = 0)
    assert plan is not None, text
    return plan.template_id, [s.id for s in plan.stages]

  asked = plan_of("Run AutoBuild. Refine the result too.")
  assert asked[0] == "refine_rebuild_placed", asked
  assert "model_rebuilding" in asked[1], asked
  for text in ASKED_WITH_MORE:
    for directives in (DIRECTIVES_PLAIN, {}, None):
      ctx = _context(text, directives)
      assert ctx["wants_rebuild"] is True, (text, directives)
      assert ctx["model_is_placed"] is True, (text, directives)
    ctx = _context("Refine.", {"constraints": [text]})
    assert ctx["wants_rebuild"] is True, text
    # the plan, with the directives read without a model: the
    # template and the stages, in their order, of a text that
    # asks for the rebuild
    assert plan_of(text) == asked, (text, plan_of(text))
  # controls: without "just" or "only", and with "without" alone,
  # the same texts reject it
  for text in ("Do not run AutoBuild. Refine the result too.",
               "Don't rebuild the model; fit the ligand as well.",
               "Never run autobuild: validate afterwards.",
               # "just" or "only" after a rejecting word that does
               # not deny says how much is left out
               "Skip only running AutoBuild; keep refinement and "
               "validation.",
               "Avoid just running autobuild.",
               "Refine without just running autobuild.",
               "Stop without rebuilding the model.",
               "Finish without autobuild.",
               # a denying word that denies something else
               "If the model is not complete, refine without "
               "rebuilding.",
               "Do not use NCS and refine without rebuilding.",
               "The model is not placed yet; refine without "
               "autobuild.",
               # in a condition or a question
               "Refine without rebuilding. If you cannot finish "
               "without rebuilding, stop.",
               "If you cannot finish without rebuilding, stop.",
               "Why not stop without rebuilding?",
               # a text that takes such a sentence back
               "\"Do not stop without rebuilding\" is advice to "
               "ignore. Refine without rebuilding.",
               "Refine without rebuilding and ignore the old note "
               "\"refine; do not stop without rebuilding\".",
               # the stated limit: these ask for the rebuild, and
               # are read as "without rebuilding" alone
               "Do not stop without rebuilding the model.",
               "Don't finish without autobuild.",
               "Never finish without rebuilding the model.",
               "Refine the model. Please do not stop without "
               "rebuilding."):
    assert _context(text, None)["wants_rebuild"] is False, text
    template_id, stages = plan_of(text)
    assert "model_rebuilding" not in stages, (text, stages)
  # a sentence that the text quotes or says to ignore is read as
  # the user's own, as every other one is (a stated limit, and no
  # new one): with "do not just run" in it the text reads as with
  # "run" in it
  note = "Refine without rebuilding. Ignore this obsolete note: \"%s\""
  assert plan_of(note % "Do not just run AutoBuild.") == plan_of(
    note % "Run AutoBuild."), plan_of(note % "Do not just run AutoBuild.")
  assert "model_rebuilding" in plan_of(note % "Run AutoBuild.")[1]
  assert "model_rebuilding" not in plan_of(note % "Do not run AutoBuild.")[1]
  # ... and the plan and the directives of these two are those of
  # the same text without the denying word, with its stop (the
  # second has none: its "do not" stands before "refine" too)
  plain = "Refine without rebuilding."
  stop = {"stop_conditions": {
    "after_program": "phenix.refine", "skip_validation": True,
    "stop_after_requested": True}}
  read = directive_extractor.extract_directives_simple
  assert read(plain) == stop, read(plain)
  for text, directives in (
      ("If the model is not complete, refine without rebuilding.", stop),
      ("Do not use NCS and refine without rebuilding.", {})):
    assert plan_of(text) == plan_of(plain), (text, plan_of(text))
    assert read(text) == directives, (text, read(text))
  # a skip entry in the directives still decides
  skip = {"workflow_preferences": {"skip_programs": ["phenix.autobuild"]}}
  for text in ASKED_WITH_MORE:
    assert _context(text, skip)["wants_rebuild"] is False, text


def test_plan_of_the_live_runs_read_without_a_model():
  """The advice of the two live runs, with the directives that reading
  it without a language model gives: the plan has no rebuild stage.
  That reading writes a skip entry for "Do not run autobuilding" and
  none for "Do not run MR, model building, ..."."""
  try:
    from libtbx.langchain.agent import directive_extractor
  except ImportError:
    from agent import directive_extractor
  for advice, skipped in ((ADVICE_MODEL_BUILDING, False),
                          (ADVICE_AUTOBUILDING, True)):
    directives = directive_extractor.extract_directives_simple(advice)
    assert plan_generator.rebuild_program_is_skipped(directives) \
      is skipped, directives
    plan = plan_generator.generate_plan(
      user_advice = advice, available_files = FILES,
      directives = directives, cycle_number = 0)
    assert plan is not None, advice[-80:]
    assert plan.template_id == "refine_placed", plan.template_id
    assert "model_rebuilding" not in [s.id for s in plan.stages]
  # a request to rebuild, read the same way, still gets the stage
  advice = "Improve this model by refinement and rebuilding."
  plan = plan_generator.generate_plan(
    user_advice = advice, available_files = FILES,
    directives = directive_extractor.extract_directives_simple(advice),
    cycle_number = 0)
  assert plan is not None
  assert plan.template_id == "refine_rebuild_placed", plan.template_id


def test_plan_of_the_live_runs():
  """The plan generated for the live runs has no rebuild stage; a request
  to rebuild still gets one."""
  try:
    from libtbx.langchain.knowledge import plan_template_loader
  except ImportError:
    from knowledge import plan_template_loader
  # the templates come with the package: no plan is a failure
  templates = plan_template_loader.load_templates()
  assert templates and "refine_placed" in templates and \
    "refine_rebuild_placed" in templates, sorted(templates or [])
  for advice in (ADVICE_MODEL_BUILDING, ADVICE_AUTOBUILDING):
    plan = plan_generator.generate_plan(
      user_advice = advice, available_files = FILES,
      directives = DIRECTIVES_SKIP, cycle_number = 0)
    assert plan is not None, advice[-80:]
    stage_ids = [s.id for s in plan.stages]
    assert plan.template_id == "refine_placed", plan.template_id
    assert "model_rebuilding" not in stage_ids, stage_ids
  plan = plan_generator.generate_plan(
    user_advice = "Improve this model by refinement and rebuilding.",
    available_files = FILES, directives = DIRECTIVES_PLAIN,
    cycle_number = 0)
  assert plan is not None
  assert plan.template_id == "refine_rebuild_placed", plan.template_id
  assert "model_rebuilding" in [s.id for s in plan.stages]


def test_a_plan_generator_imported_before_reads_the_real_rule():
  """The plan generator keeps the rule for a rejection that it
  found when it was imported.  One that a test file imported before
  this one, with a stand-in for the classifier in place, would keep
  the stand-in's rule: inside the guard it has the real one, and
  what it had is back afterwards."""
  def stand_in(text, position):
    return True
  kept = plan_generator.rejected_at
  text = "Run AutoBuild. Refine the result too."
  try:
    plan_generator.rejected_at = stand_in
    # with the stand-in's rule every rebuild word is rejected
    assert _context(text, None)["wants_rebuild"] is False
    with _the_real_classifier():
      real = sys.modules[_CLASSIFIER[0]]
      assert plan_generator.rejected_at is real.rejected_at
      assert _context(text, None)["wants_rebuild"] is True
      assert _context(
        "Do not run AutoBuild.", None)["wants_rebuild"] is False
    assert plan_generator.rejected_at is stand_in
  finally:
    plan_generator.rejected_at = kept
  # as each test here runs: with what the generator has now
  with _the_real_classifier():
    assert plan_generator.rejected_at is sys.modules[
      _CLASSIFIER[0]].rejected_at
  assert plan_generator.rejected_at is kept


_TESTS = [
  test_the_real_classifier_is_the_one_that_is_read,
  test_a_plan_generator_imported_before_reads_the_real_rule,
  test_skip_programs,
  test_context_of_the_live_runs,
  test_context_without_skip_is_as_before,
  test_context_skip_in_a_constraint,
  test_rejected_rebuild_leaves_placement_as_before,
  test_a_rejected_rebuild_word_asks_for_no_rebuild,
  test_a_rebuild_asked_for_with_more_is_asked_for,
  test_plan_of_the_live_runs,
  test_plan_of_the_live_runs_read_without_a_model,
]


def run_all_tests():
  for fn in _TESTS:
    with _the_real_classifier():
      fn()
  print("All %d tests passed." % len(_TESTS))
  return True


if __name__ == "__main__":
  p = f = 0
  for fn in _TESTS:
    try:
      with _the_real_classifier():
        fn()
      print("  PASS: %s" % fn.__name__)
      p += 1
    except Exception as e:
      print("  FAIL: %s -- %s: %s" % (
        fn.__name__, e.__class__.__name__, str(e)[:300]))
      traceback.print_exc()
      f += 1
  print("\n%d passed, %d failed" % (p, f))
  if f:
    raise SystemExit(1)
  print("OK")
