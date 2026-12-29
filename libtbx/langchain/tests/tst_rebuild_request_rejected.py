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

import sys
import traceback
import types

try:
  from tests.tst_utils import (
    the_real_classifier, CLASSIFIER_MODULES)
except ImportError:
  from libtbx.langchain.tests.tst_utils import (
    the_real_classifier, CLASSIFIER_MODULES)

# (the plan generator takes the rule for a rejection from the
# classifier when it is first imported)
with the_real_classifier():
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
  parents = [name.rpartition(".")[0] for name in CLASSIFIER_MODULES]

  def found():
    return [sys.modules.get(name) for name in CLASSIFIER_MODULES] + [
      getattr(sys.modules.get(parent), "intent_classifier", None)
      for parent in parents]
  with the_real_classifier():
    real = sys.modules[CLASSIFIER_MODULES[0]]
  assert hasattr(real, "rejected_at")
  kept = found()
  made = [parent for parent in parents if parent not in sys.modules]
  stand_in = types.ModuleType("stand_in")
  try:
    for parent in made:
      sys.modules[parent] = types.ModuleType(parent)
    # a stand-in under both names and in both packages
    for name, parent in zip(CLASSIFIER_MODULES, parents):
      sys.modules[name] = stand_in
      sys.modules[parent].intent_classifier = stand_in
    left = found()
    assert all(m is stand_in for m in left), left
    with the_real_classifier():
      inside = found()
    assert all(m is inside[0] for m in inside), inside
    assert hasattr(inside[0], "rejected_at"), inside
    after = found()
    assert all(m is stand_in for m in after), after
  finally:
    for name, parent, module, attribute in zip(
        CLASSIFIER_MODULES, parents, kept[:2], kept[2:]):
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
  the rebuild words is not rejected.  (Not where the text asks for MR:
  test_a_request_for_mr_keeps_mr.)"""
  skip = {"workflow_preferences": {"skip_programs": ["phenix.autobuild"]}}
  for advice, asked in (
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
  # small words between the rejecting word and the verb
  "There is no need to run autobuild.",
  "Do not even try to run autobuild.",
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
  # other words between the rejecting word and the rebuild word:
  # not seen
  "There is no time for autobuild.",
  # a list is read only if each thing in it before the rebuild word
  # is a step: these reject something else
  "Do not use the only template or autobuild.",
  "Without NCS restraints, refine or rebuild the model.",
  "Avoid overfitting, refine or rebuild as needed.",
  # a rejection of more than a limit rejects nothing
  "Do not run autobuild for more than 2 cycles.",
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
               "\"Do not stop without rebuilding\" is advice to "
               "ignore. Refine without rebuilding.",
               "Refine without rebuilding and ignore the old note "
               "\"refine; do not stop without rebuilding\".",
               # the stated limit: these ask for the rebuild, and
               # are read as a rejection of it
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
    with the_real_classifier():
      real = sys.modules[CLASSIFIER_MODULES[0]]
      assert plan_generator.rejected_at is real.rejected_at
      assert _context(text, None)["wants_rebuild"] is True
      assert _context(
        "Do not run AutoBuild.", None)["wants_rebuild"] is False
    assert plan_generator.rejected_at is stand_in
  finally:
    plan_generator.rejected_at = kept
  # as each test here runs: with what the generator has now
  with the_real_classifier():
    assert plan_generator.rejected_at is sys.modules[
      CLASSIFIER_MODULES[0]].rejected_at
  assert plan_generator.rejected_at is kept


SEARCH = ["search_model.pdb", "data.mtz", "seq.fa"]
MODEL = ["model.pdb", "data.mtz"]
RULES = "read without a language model"
_NO_REBUILD = {"constraints": ["Do not rebuild the model"],
               "workflow_preferences": {"skip_programs": ["phenix.autobuild"]}}
_LIGAND = {"stop_conditions": {"after_program": "phenix.ligandfit"},
           "workflow_preferences": {"prefer_programs": ["phenix.ligandfit"]}}


def _plan(advice, files, directives):
  """(template, has an MR stage, has a rebuild stage) of the plan."""
  if directives == RULES:
    try:
      from libtbx.langchain.agent import directive_extractor
    except ImportError:
      from agent import directive_extractor
    directives = directive_extractor.extract_directives_simple(advice)
  plan = plan_generator.generate_plan(
    user_advice = advice, available_files = files,
    directives = directives, cycle_number = 0)
  assert plan is not None, advice
  stages = [s.id for s in plan.stages]
  return (plan.template_id, "molecular_replacement" in stages,
          "model_rebuilding" in stages)


def _check(rows):
  for advice, files, directives, expected in rows:
    found = _plan(advice, files, directives)
    assert found == expected, (advice, directives, found, expected)


def test_a_request_for_mr_keeps_mr():
  """A request for MR in plain words (a request verb before the MR
  word: "solve by MR", "run phaser") stands against every word that
  says "the model is placed": a rebuild word (asked for or rejected),
  a constraint of the language model ("refine", "validate"), the stop
  program, a preferred ligand fit.  The plan has its MR stage.  (Each
  of these gave a plan for a placed model, with no MR.)"""
  _check((
    ("Solve by molecular replacement with Phaser. Do not rebuild.",
     SEARCH, RULES, ("mr_refine", True, False)),
    ("Solve by molecular replacement with Phaser. Do not rebuild.",
     SEARCH, _NO_REBUILD, ("mr_refine", True, False)),
    ("Solve by molecular replacement with phaser. "
     "Do not run autobuilding.", SEARCH, RULES, ("mr_refine", True, False)),
    ("Solve by MR. No autobuild.", SEARCH, RULES,
     ("mr_refine", True, False)),
    ("Solve by molecular replacement with Phaser, then rebuild.",
     SEARCH, RULES, ("mr_refine", True, True)),
    ("Solve by molecular replacement with Phaser, then refine.", SEARCH,
     {"constraints": ["Refine the model after molecular replacement"]},
     ("mr_refine", True, True)),
    ("Solve by molecular replacement with Phaser.", SEARCH,
     {"constraints": ["Validate the final model"]},
     ("mr_refine", True, True)),
    ("Solve by molecular replacement with Phaser.", SEARCH,
     {"constraints": ["Rebuild the model after MR"]},
     ("mr_refine", True, True)),
    ("Solve by molecular replacement with Phaser and stop after "
     "refinement.", SEARCH,
     {"stop_conditions": {"after_program": "phenix.refine"}},
     ("mr_refine", True, True)),
    ("Use the AlphaFold model for molecular replacement.", SEARCH,
     {"constraints": ["Use AlphaFold model as MR search model",
                      "Refine after MR"]}, ("mr_refine", True, True)),
    # "do not just": MR is asked for, with more
    ("Do not just run phaser. Refine too.", SEARCH,
     {"constraints": ["Refine after phaser"]}, ("mr_refine", True, True)),
    # words of what was done, is still to come or is wanted
    ("Once Phaser has placed the model, refine it.", SEARCH, None,
     ("mr_refine", True, True)),
    ("The search model must be placed by molecular replacement before "
     "refinement.", SEARCH, None, ("mr_refine", True, True)),
    ("Get an MR solution from Phaser, then refine.", SEARCH, None,
     ("mr_refine", True, True)),
    ("Solve this dataset using the MR model as a search model.", SEARCH,
     None, ("mr_refine", True, True)),
    ("Use the MR model as the search model for the new crystal.", SEARCH,
     None, ("mr_refine", True, True)),
    ("Solve the new dataset using the MR model.", SEARCH, None,
     ("mr_refine", True, True)),
    ("Find a molecular replacement solution, then refine it.", SEARCH,
     {"constraints": ["Refine the model"]}, ("mr_refine", True, True)),
    ("Perform a new molecular replacement search, then refine.", SEARCH,
     {"constraints": ["Refine the model"]}, ("mr_refine", True, True)),
    ("Find a solution with phenix.phaser, then refine.", SEARCH,
     {"constraints": ["Refine the model"]}, ("mr_refine", True, True)),
    ("Use model.pdb as a search model for molecular replacement.", SEARCH,
     {"constraints": ["Refine the model"]}, ("mr_refine", True, True)),
    ("Get a good molecular replacement solution from Phaser, then "
     "refine.", SEARCH, None, ("mr_refine", True, True)),
    ("Molecular replacement. Once the search model has been placed by "
     "Phaser, refine it.", SEARCH, None, ("mr_refine", True, True)),
    ("I want the structure solved by molecular replacement and then "
     "refined.", SEARCH, None, ("mr_refine", True, True)),
    ("I want a good molecular replacement solution from Phaser, then "
     "refine it.", SEARCH, None, ("mr_refine", True, True)),
    ("Use the model from Phaser as a search model for molecular "
     "replacement.", SEARCH, None, ("mr_refine", True, True)),
    # an MR word at the end of a sentence or before a comma
    ("Run MR. Do not rebuild.", SEARCH, None, ("mr_refine", True, False)),
    ("Run MR, then refine.", SEARCH, None, ("mr_refine", True, True)),
    # "already placed", of something that is not the model
    ("Molecular replacement with the search model; waters have already "
     "been placed in it.", SEARCH, None, ("mr_refine", True, True)),
    ("Phaser MR with the apo structure. The ligand is already placed in "
     "a separate file.", SEARCH, None, ("mr_refine", True, True)),
    ("Run MR with search_model.pdb, then fit the ligand.",
     SEARCH + ["LIG.cif"], _LIGAND, ("mr_refine_ligand", True, True)),
  ))


# The live run of 2026-12-27 (Ran R76E, "Solve this structure by
# molecular replacement with the wild-type model, then refine and
# rebuild. The mutant may have a conformational change."): the text
# as the language model rewrote it, and its directives
ADVICE_RAN = """1. **Input Files Found**: None

2. **Experiment Type**: MR (X-ray molecular replacement). This is inferred from the user's request for molecular replacement with a wild-type search model. No data files are loaded yet, so it cannot be confirmed from file extensions. Reflection data (.mtz/.sca/.hkl), a wild-type model (.pdb/.cif) and ideally a mutant sequence file are expected.

3. **Primary Goal**: Determine the mutant protein structure by:
   - running molecular replacement (Phaser) with the wild-type model as the search model,
   - then running iterative refinement (phenix.refine) and model rebuilding (e.g., AutoBuild or rebuilding against the mutant sequence).

   The mutant may adopt a conformational change relative to wild type, so rebuilding is essential.

4. **Key Parameters**:
   - Wavelength: Not specified
   - Resolution limit: Not specified
   - Number of expected sites: Not applicable (MR)
   - Heavy atom type: Not applicable
   - Space group: Not specified

5. **Program Parameters**: None

6. **Special Instructions**:
   - Use the wild-type model as the MR search model.
   - **Search model preparation**: Consider trimming or pruning the wild-type model (e.g., with phenix.process_predicted_model or Sculptor) or removing flexible regions before MR.
   - **Conformational change**:
     - If MR with the whole model is weak, consider splitting the model into domains or rigid bodies for an ensemble or multi-component search.
     - After MR, inspect difference maps for regions that deviate from wild type.
   - **Rebuilding**:
     - Apply the mutation(s) to match the mutant sequence if one is provided.
     - Rebuild regions that changed conformation, e.g., AutoBuild using the MR solution and the mutant sequence.
   - **Refinement**: Follow rebuilding with further refinement cycles until R-work and R-free converge to reasonable values for the resolution.
   - No ligands or quality targets were specified.

7. **Stop Condition**: None"""
DIRECTIVES_RAN = {
  "workflow_preferences": {
    "use_molecular_replacement": True
  },
  "constraints": [
    "Use the wild-type model as the molecular replacement search model",
    "After molecular replacement, refine and then rebuild the model",
    "The mutant may have a conformational change relative to wild type, so rebuild regions that deviate"
  ]
}
FILES_RAN = ["R76E.fa", "RanGDP.pdb", "Ran_R76E.mtz"]


def test_the_directive_for_mr_is_a_request_for_mr():
  """use_molecular_replacement: True in the workflow preferences of
  the directives is a request for MR, beside the words of the advice:
  the language model wrote "Determine the mutant protein structure
  by: - running molecular replacement (Phaser) ...", which is no
  request in plain words, and "rebuild" marked the model as placed.
  Only True counts, and not where phenix.phaser is on the skip list."""
  assert "\n   - running molecular replacement (Phaser)" in ADVICE_RAN
  mr = DIRECTIVES_RAN["workflow_preferences"]
  assert mr == {"use_molecular_replacement": True}, mr

  def with_preferences(preferences):
    directives = dict(DIRECTIVES_RAN)
    if preferences is None:
      del directives["workflow_preferences"]
    else:
      directives["workflow_preferences"] = preferences
    return directives

  placed = ("refine_rebuild_placed", False, True)
  _check((
    (ADVICE_RAN, FILES_RAN, DIRECTIVES_RAN, ("mr_refine", True, True)),
    # without it, or with anything that is not True: as before
    (ADVICE_RAN, FILES_RAN, with_preferences(None), placed),
    (ADVICE_RAN, FILES_RAN, with_preferences({}), placed),
    (ADVICE_RAN, FILES_RAN,
     with_preferences({"use_molecular_replacement": False}), placed),
    (ADVICE_RAN, FILES_RAN,
     with_preferences({"use_molecular_replacement": "no"}), placed),
    (ADVICE_RAN, FILES_RAN,
     with_preferences({"use_molecular_replacement": None}), placed),
    # MR that is not to be run is not asked for
    (ADVICE_RAN, FILES_RAN,
     with_preferences({"use_molecular_replacement": True,
                       "skip_programs": ["phenix.phaser"]}), placed),
    # with a plain text and a constraint that says "refine"
    ("Refine the model.", MODEL,
     {"constraints": ["Refine and validate the model"]},
     ("refine_placed", False, False)),
    ("Refine the model.", MODEL,
     {"constraints": ["Refine and validate the model"],
      "workflow_preferences": {"use_molecular_replacement": True}},
     ("mr_refine", True, True)),
  ))
  # the directives are not changed by the reading
  assert DIRECTIVES_RAN["workflow_preferences"] == {
    "use_molecular_replacement": True}


# The user refuses MR; the language model's reply asks for it.
MR_REFUSED = (
  "Do not run MR.", "Do not run molecular replacement.",
  "Do not run Phaser.", "No MR.", "Skip MR.",
  "Skip molecular replacement.", "Don't do molecular replacement.",
  "The model is already placed; do not run phaser.",
)


def test_a_directive_for_mr_does_not_stand_against_a_refusal():
  """Where the user's words refuse MR and ask for none, the
  directive use_molecular_replacement: True is no request: the plan
  is the one without the directive.  Where the words both refuse
  and ask ("Do not run Phaser twice.  Solve by MR."), the request
  stands."""
  asked = {"workflow_preferences": {"use_molecular_replacement": True}}
  for refusal in MR_REFUSED:
    advice = refusal + " Refine the model."
    without = _plan(advice, MODEL, {})
    found = _plan(advice, MODEL, asked)
    assert found == without, (advice, found, without)
  # (with "molecular replacement" or "phaser" in the text the plan
  # has an MR stage with or without the directive, as before)
  assert _plan("Do not run MR. Refine the model.", MODEL, asked) == (
    "refine_placed", False, False)
  found = _plan("Do not run Phaser twice. Solve by MR.", MODEL, asked)
  assert found[1] is True, found


def test_without_a_request_for_mr_the_plan_is_as_before():
  """No MR word, one that is rejected, or one that is only named
  (no request verb before it): the words that say the model is
  placed count as before."""
  _check((
    ("Solve by molecular replacement with Phaser.", SEARCH, RULES,
     ("mr_refine", True, True)),
    ("Refine without rebuilding.", MODEL, RULES,
     ("refine_placed", False, False)),
    ("Refine the model.", MODEL,
     {"constraints": ["Refine the model after molecular replacement"]},
     ("refine_placed", False, False)),
    ("Do not run MR or autobuilding.", MODEL, RULES,
     ("refine_placed", False, False)),
    ("Do not run MR. Refine the model.", MODEL, RULES,
     ("refine_placed", False, False)),
    ("No phaser. Refine and validate.", MODEL,
     {"constraints": ["Refine and validate"]},
     ("refine_placed", False, False)),
    ("Do not rebuild.", MODEL, RULES, ("refine_placed", False, False)),
    ("Refine the model. Use the given phases, not molecular replacement.",
     MODEL, {"constraints": ["Refine the model"]},
     ("refine_placed", False, False)),
    # a request verb that asks for something else: as before
    ("3. **Primary Goal**: Refine the supplied model.\n6. **Special "
     "Instructions**: Use the same resolution cutoff as in the Phaser "
     "run.", MODEL, {"constraints": ["Refine and validate the model"]},
     ("refine_placed", False, False)),
    ("Use the same settings as for MR.", MODEL,
     {"constraints": ["Refine and validate the model"]},
     ("refine_placed", False, False)),
    ("Run xtriage and refinement and check that phaser gave the right "
     "space group.", MODEL,
     {"constraints": ["Refine and validate the model"]},
     ("refine_placed", False, False)),
    ("3. **Primary Goal**: Refine the supplied model.\n6. **Special "
     "Instructions**: Use the original Phaser log to check symmetry.",
     MODEL + ["PHASER.log"],
     {"constraints": ["Refine and validate the model"]},
     ("refine_placed", False, False)),
    ("Get the phaser log and refine the model.", MODEL,
     {"constraints": ["Refine and validate the model"]},
     ("refine_placed", False, False)),
    ("Refine the model. Use PHASER.log to check the space group.",
     MODEL + ["PHASER.log"],
     {"constraints": ["Refine and validate the model"]},
     ("refine_placed", False, False)),
    ("3. **Primary Goal**: Refine the supplied model.\n6. **Special "
     "Instructions**: Determine the space group using the Phaser log.",
     MODEL, {"constraints": ["Refine and validate the model"]},
     ("refine_placed", False, False)),
    ("Refine with the same resolution limit as with phaser.", MODEL,
     {"constraints": ["Refine and validate the model"]},
     ("refine_placed", False, False)),
    ("Use this resolution cutoff for the Phaser output files too.", MODEL,
     {"constraints": ["Refine and validate the model"]},
     ("refine_placed", False, False)),
    # MR that was done, or "placed", in a doubtful clause: as before
    ("Use the model from Phaser (previous dataset, space group P212121) "
     "as a search model for the new crystal form.", SEARCH, None,
     ("mr_refine", True, True)),
    ("Make sure that MR has run before refinement.", SEARCH, {},
     ("mr_refine", True, True)),
    ("Tell me whether the model was placed by MR.", SEARCH, {},
     ("mr_refine", True, True)),
    ("I would like the structure solved by molecular replacement.",
     SEARCH, {}, ("mr_refine", True, True)),
    ("3. **Primary Goal**: Solve the structure.\n6. **Special "
     "Instructions**: Once Phaser has placed the model, refine the MR "
     "solution.", SEARCH, {}, ("mr_refine", True, True)),
    ("Use the model from Phaser as a search model for the new crystal "
     "form.", SEARCH, {}, ("mr_refine", True, True)),
    ("Do not assume the model is already placed; it is a search model "
     "for MR.", SEARCH, {}, ("mr_refine", True, True)),
    ("Check whether the model was placed by MR.", SEARCH, {},
     ("mr_refine", True, True)),
    ("It is not true that the model is already placed, MR is needed.",
     SEARCH, {}, ("mr_refine", True, True)),
    ("Run refinement after phaser.", MODEL,
     {"constraints": ["Refine and validate the model"]},
     ("refine_placed", False, False)),
    ("Use the phaser coordinates and refine.", MODEL,
     {"constraints": ["Refine and validate the model"]},
     ("refine_placed", False, False)),
    # "phaser" inside another word is no MR word
    ("Use the phaser_1 results and refine the model.", MODEL,
     {"constraints": ["Refine and validate the model"]},
     ("refine_placed", False, False)),
    # rejected by a word further back: as before
    ("Avoid using the phaser output.", MODEL, None,
     ("mr_refine", True, True)),
    ("Run refinement with the phaser coordinates.", MODEL,
     {"constraints": ["Refine and validate the model"]},
     ("refine_placed", False, False)),
    # MR only named: as before, the constraint says "placed"
    ("After MR is done, refine the model.", SEARCH,
     {"constraints": ["Refine the model"]}, ("refine_placed", False, False)),
    ("3. **Primary Goal**: Refine the supplied model.\n"
     "6. **Special Instructions**: MR should not be run.", MODEL,
     {"constraints": ["Refine and validate the model"]},
     ("refine_placed", False, False)),
    ("Phaser was used to place the model. Refine and validate it.", MODEL,
     {"constraints": ["Refine and validate the model"]},
     ("refine_placed", False, False)),
    ("Refine the model. Phaser gave a TFZ of 12.", MODEL,
     {"constraints": ["Refine and validate the model"]},
     ("refine_placed", False, False)),
    ("Do the refinement and skip phaser.", MODEL,
     {"constraints": ["Refine the model"]}, ("refine_placed", False, False)),
    ("Use the files in the phaser_1 folder and refine the model.", MODEL,
     {"constraints": ["Refine the model"]}, ("refine_placed", False, False)),
    ("Skip phaser and refine the model.", MODEL,
     {"constraints": ["Refine the model"]}, ("refine_placed", False, False)),
    # polder in a constraint or as the stop program: placed, as before
    ("Solve by molecular replacement with Phaser, then calculate an omit "
     "map and stop.", SEARCH,
     {"stop_conditions": {"after_program": "phenix.polder"}},
     ("refine_placed_polder", False, False)),
    ("Run phaser, then make an omit map.", SEARCH,
     {"constraints": ["Refine the model", "Calculate a polder map"]},
     ("refine_placed", False, False)),
    # MR is not needed, or a folder is named after it
    ("There is no need to run phaser. Refine the model.", MODEL,
     {"constraints": ["Refine the model"]}, ("refine_placed", False, False)),
    ("MR is not needed. Refine the model.", MODEL,
     {"constraints": ["Refine the model"]}, ("refine_placed", False, False)),
    ("Refine the model. MR is unnecessary.", MODEL,
     {"constraints": ["Refine and validate the model"]},
     ("refine_placed", False, False)),
    ("Refine the model in the phaser_1 folder.", MODEL,
     {"constraints": ["Refine the model"]}, ("refine_placed", False, False)),
    ("Improve this model by refinement and rebuilding.", MODEL, RULES,
     ("refine_rebuild_placed", False, True)),
    ("Skip MR; the model is placed. Refine and validate.", MODEL, RULES,
     ("refine_placed", False, False)),
    # polder always means a placed model, as before
    ("Calculate polder maps for the MR solution.", MODEL, RULES,
     ("refine_placed_polder", False, False)),
    ("Run phaser, then calculate polder maps.", MODEL, RULES,
     ("refine_placed_polder", False, False)),
    # MR under a condition, for later, in doubt or in a question is
    # no request in plain words
    ("Refine the model first. If R-free stays above 0.40, run Phaser.",
     MODEL, {"constraints": ["Refine the model"]},
     ("refine_placed", False, False)),
    ("Refine first; run Phaser only if R-free does not drop.", MODEL,
     {"constraints": ["Refine the model"]}, ("refine_placed", False, False)),
    ("Refine the model. Run phaser if needed.", MODEL,
     {"constraints": ["Refine the model"]}, ("refine_placed", False, False)),
    ("Refine the model. You may run Phaser later.", MODEL,
     {"constraints": ["Refine the model"]}, ("refine_placed", False, False)),
    ("Refine the model, and when that is done try MR with the other "
     "model.", MODEL, {"constraints": ["Refine the model"]},
     ("refine_placed", False, False)),
    ("Should I run Phaser again?", MODEL,
     {"constraints": ["Refine the model"]}, ("refine_placed", False, False)),
    ("Do I need to run phaser?", MODEL,
     {"constraints": ["Refine the model"]}, ("refine_placed", False, False)),
    ("I do not think it is necessary to run Phaser. Refine the model.",
     MODEL, {"constraints": ["Refine the model"]},
     ("refine_placed", False, False)),
    # MR named in "Phaser-placed", run a moment ago, as a last resort
    # or in a question that ends the text: as before
    ("Use the Phaser-placed model and refine it.", MODEL,
     {"constraints": ["Refine and validate the model"]},
     ("refine_placed", False, False)),
    ("Refine the supplied model. I have just run Phaser.", MODEL,
     {"constraints": ["Refine and validate the model"]},
     ("refine_placed", False, False)),
    ("Refine the model; only run Phaser as a last resort.", MODEL,
     {"constraints": ["Refine and validate the model"]},
     ("refine_placed", False, False)),
    ("Refine the supplied model. Why run Phaser again?", MODEL,
     {"constraints": ["Refine and validate the model"]},
     ("refine_placed", False, False)),
    # MR that failed, is denied or was for other data: as before
    ("Phaser was run but failed to find a solution. Solve the "
     "structure.", SEARCH, None, ("mr_refine", True, True)),
    ("The search model has not yet been placed by molecular "
     "replacement. Solve the structure.", SEARCH, None,
     ("mr_refine", True, True)),
    ("Use the model from Phaser to solve the new dataset.", SEARCH,
     None, ("mr_refine", True, True)),
    # "Phaser's solution" is the solution, and no request for MR
    ("3. **Primary Goal**: Refine the supplied model.\n6. **Special "
     "Instructions**: Use Phaser's solution as the starting model.",
     MODEL, {"stop_conditions": {"after_program": "phenix.refine"}},
     ("refine_placed", False, False)),
  ))


def test_mr_that_was_done_is_no_request():
  """A text that names MR as what was done ("the MR solution", "came
  from Phaser", "we have already run Phaser") asks for no MR, and it
  marks no model as placed either: each of these gets the plan it
  had before the MR words were read (with the constraint of the
  language model that says "refine", the plan for a placed model;
  without it, as before, the MR plan)."""
  refine = {"constraints": ["Refine and validate the model"]}
  _check((
    # MR that was run ("did run"), a file of it ("the Phaser PDB"),
    # and settings "as used for MR"
    ("We did run Phaser successfully. The model is already placed; "
     "refine and validate it.",
     MODEL, refine, ("refine_placed", False, False)),
    ("The model is already placed. Use the Phaser PDB as the starting "
     "model. Do not rerun MR; refine and validate it.",
     MODEL, refine, ("refine_placed", False, False)),
    ("The model is already placed. Refine it. Use the same settings "
     "as used for MR.",
     MODEL, refine, ("refine_placed", False, False)),
    # (an outside review, 2026-12-29: MR that was run, with an adverb
    # between; and phaser on the skip list of the directives stands
    # against the words of the text)
    ("I have successfully run Phaser. Refine and validate the "
     "resulting model.",
     MODEL, refine, ("refine_placed", False, False)),
    ("We had previously run phaser on these data. Refine the model.",
     MODEL, refine, ("refine_placed", False, False)),
    ("Use Phaser's best solution. Do not run Phaser again. Refine "
     "without rebuilding.",
     MODEL, {"stop_conditions": {"start_with_program": "phenix.phaser"},
             "workflow_preferences": {"skip_programs": ["phenix.phaser"]}},
     ("refine_placed", False, False)),
    # "already placed" said plainly stands against a request beside it
    ("The model is already placed. Run phaser only to check, then "
     "refine.",
     MODEL, refine, ("refine_placed", False, False)),
    # (placed wrongly is not placed: the request stands)
    ("Run phaser again; the model is already placed in the wrong "
     "cell.", SEARCH, refine, ("mr_refine", True, True)),
    ("Rebuild the phaser solution.",
     MODEL, RULES, ("refine_rebuild_placed", False, True)),
    ("Refine the MR solution.",
     MODEL, refine, ("refine_placed", False, False)),
    ("Refine the MR solution.",
     MODEL, None, ("mr_refine", True, True)),
    ("Refine Phaser's solution.",
     MODEL, None, ("mr_refine", True, True)),
    ("This model came from Phaser. Refine it and validate.",
     MODEL, refine, ("refine_placed", False, False)),
    ("This model came from Phaser. Refine it and validate.",
     MODEL, None, ("mr_refine", True, True)),
    ("Refine the molecular replacement solution and rebuild "
     "it.",
     MODEL, None, ("refine_rebuild_placed", False, True)),
    ("The model is already placed by MR. Refine it.",
     MODEL, None, ("refine_placed", False, False)),
    ("Phaser has placed the model. Refine it.",
     MODEL, None, ("mr_refine", True, True)),
    ("MR has already been done. Refine the model.",
     MODEL, refine, ("refine_placed", False, False)),
    ("MR has already been done. Refine the model.",
     MODEL, None, ("mr_refine", True, True)),
    ("Phaser was run yesterday. Refine the output model.",
     MODEL, refine, ("refine_placed", False, False)),
    ("Phaser was run yesterday. Refine the output model.",
     MODEL, None, ("mr_refine", True, True)),
    ("The structure was solved by molecular replacement. "
     "Refine it.",
     MODEL, refine, ("refine_placed", False, False)),
    ("The structure was solved by molecular replacement. "
     "Refine it.",
     MODEL, None, ("mr_refine", True, True)),
    ("Refine the phaser output.",
     MODEL, refine, ("refine_placed", False, False)),
    ("Refine the phaser output.",
     MODEL, None, ("mr_refine", True, True)),
    ("Post-MR refinement of the model.",
     MODEL, refine, ("refine_placed", False, False)),
    ("Post-MR refinement of the model.",
     MODEL, None, ("mr_refine", True, True)),
    ("Use the model placed by phaser and refine it.",
     MODEL, refine, ("refine_placed", False, False)),
    ("Use the model placed by phaser and refine it.",
     MODEL, None, ("mr_refine", True, True)),
    ("Run refinement with the model placed by phaser.",
     MODEL, refine, ("refine_placed", False, False)),
    ("Run refinement with the model placed by phaser.",
     MODEL, None, ("mr_refine", True, True)),
    ("I want you to refine the phaser solution.",
     MODEL, refine, ("refine_placed", False, False)),
    ("I want you to refine the phaser solution.",
     MODEL, None, ("mr_refine", True, True)),
    ("I want to refine the model from phaser.",
     MODEL, refine, ("refine_placed", False, False)),
    ("I want to refine the model from phaser.",
     MODEL, None, ("mr_refine", True, True)),
    ("Refine the model obtained with Phaser. Do not rebuild.",
     MODEL, None, ("refine_placed", False, False)),
    ("Use the Phaser solution from the previous MR run. "
     "Refine it and do not rebuild.",
     MODEL, refine, ("refine_placed", False, False)),
    ("Use the Phaser solution from the previous MR run. "
     "Refine it and do not rebuild.",
     MODEL, None, ("refine_placed", False, False)),
    ("Refine the model produced by Phaser.",
     MODEL, refine, ("refine_placed", False, False)),
    ("Refine the model produced by Phaser.",
     MODEL, None, ("mr_refine", True, True)),
    ("Run refinement using the model placed by "
     "phenix.phaser.",
     MODEL, refine, ("refine_placed", False, False)),
    ("Run refinement using the model placed by "
     "phenix.phaser.",
     MODEL, None, ("mr_refine", True, True)),
    ("Refine the MR solution; it is unnecessary to run "
     "Phaser again.",
     MODEL, refine, ("refine_placed", False, False)),
    ("Refine the MR solution; it is unnecessary to run "
     "Phaser again.",
     MODEL, None, ("mr_refine", True, True)),
    ("Refine the model. Use the Phaser MR solution.",
     MODEL, refine, ("refine_placed", False, False)),
    ("Refine the model. Use the Phaser MR solution.",
     MODEL, None, ("mr_refine", True, True)),
    ("Refine the phaser-placed model.",
     MODEL, refine, ("refine_placed", False, False)),
    ("Refine the phaser-placed model.",
     MODEL, None, ("mr_refine", True, True)),
    ("Refine the **MR solution**.",
     MODEL, refine, ("refine_placed", False, False)),
    ("Refine the **MR solution**.",
     MODEL, None, ("mr_refine", True, True)),
    ("3. **Primary Goal**: Refine the supplied model.\n6. "
     "**Special Instructions**: We have already run Phaser.",
     MODEL, refine, ("refine_placed", False, False)),
    ("3. **Primary Goal**: Refine the supplied model.\n6. "
     "**Special Instructions**: We have already run Phaser.",
     MODEL, None, ("mr_refine", True, True)),
    ("3. **Primary Goal**: Refine the **MR solution**.\n6. "
     "**Special Instructions**: Do not rebuild.",
     MODEL, None, ("refine_placed", False, False)),
    ("Refine the MR solution. Use the same settings as "
     "before MR. Do not rebuild.",
     MODEL, None, ("refine_placed", False, False)),
    ("Refine the MR solution. Do not use a different model "
     "for MR.",
     MODEL, refine, ("refine_placed", False, False)),
    ("Refine the MR solution. Do not use a different model "
     "for MR.",
     MODEL, None, ("mr_refine", True, True)),
    ("Refine the MR solution. Use the same test set. MR gave "
     "a TFZ of 12.",
     MODEL, refine, ("refine_placed", False, False)),
    ("Refine the MR solution. Use the same test set. MR gave "
     "a TFZ of 12.",
     MODEL, None, ("mr_refine", True, True)),
    ("Stop if R-free rises. Phaser has placed the model; "
     "refine it.",
     MODEL, refine, ("refine_placed", False, False)),
    ("Stop if R-free rises. Phaser has placed the model; "
     "refine it.",
     MODEL, None, ("mr_refine", True, True)),
    ("Do not add waters\nRefine the MR solution",
     MODEL, refine, ("refine_placed", False, False)),
    ("Do not add waters\nRefine the MR solution",
     MODEL, None, ("mr_refine", True, True)),
    ("Use the phaser solution and refine it.",
     MODEL, None, ("mr_refine", True, True)),
    ("Use the model from phaser. Do not run MR again.",
     MODEL, None, ("mr_refine", True, True)),
    ("The model came from Phaser on another crystal form; "
     "place it in this cell.",
     SEARCH, None, ("mr_refine", True, True)),
    ("We have already run Phaser. Refine the model.",
     MODEL, refine, ("refine_placed", False, False)),
    ("We have already run Phaser. Refine the model.",
     MODEL, None, ("mr_refine", True, True)),
  ))
  _check((
    ("This is not an MR solution. Solve by MR with phaser.", SEARCH, None,
     ("mr_refine", True, True)),
    ("Find the MR solution with phaser, then refine.", SEARCH,
     {"constraints": ["Refine after MR"]}, ("mr_refine", True, True)),
    # MR asked for in plain words, beside words of what was done
    ("Primary Goal: Solve structure by MR\nStop Condition: Stop after "
     "molecular replacement (i.e., once Phaser returns an MR solution).",
     SEARCH, {"constraints": ["Stop after MR"]}, ("mr_refine", True, True)),
    ("Just run phaser to test the MR solution.", SEARCH, None,
     ("mr_refine", True, True)),
    ("Run phaser again; the model is already placed in the wrong cell.",
     SEARCH, None, ("mr_refine", True, True)),
    # (the dot of a program name and a wrapped line end no clause; the
    # verb may be far from the MR word)
    ("The model is already placed in the wrong cell. Run phenix.phaser "
     "again.", SEARCH, None, ("mr_refine", True, True)),
    ("3. **Primary Goal**: Solve by\nMR and refine the MR solution.",
     SEARCH, None, ("mr_refine", True, True)),
    ("3. **Primary Goal**: Solve the structure using the supplied search "
     "model by molecular replacement.\n7. **Stop Condition**: Refine the "
     "MR solution.", SEARCH, None, ("mr_refine", True, True)),
    ("The model is already placed in the wrong cell. Solve the structure "
     "using the supplied AlphaFold search model with all chains included "
     "and a fixed composition by molecular replacement.", SEARCH, None,
     ("mr_refine", True, True)),
    ("3. **Primary Goal**: Solve using the search model\nby molecular "
     "replacement. Refine the MR solution.", SEARCH, None,
     ("mr_refine", True, True)),
  ))


def test_a_rejected_rebuild_takes_the_rebuild_stage_out():
  """Where every rebuild word of the advice or of a constraint is
  rejected, or the rebuild program is skipped, the plan has no
  rebuild stage, whichever plan it is.  A rebuild that is asked for
  anywhere keeps it."""
  skip = {"workflow_preferences": {"skip_programs": ["phenix.autobuild"]}}
  _check((
    ("Solve the structure. Do not rebuild.", ["seq.fa", "data.mtz"],
     RULES, ("predict_refine", False, False)),
    ("Solve the structure.", ["seq.fa", "data.mtz"], skip,
     ("predict_refine", False, False)),
    ("Solve the structure.", ["seq.fa", "data.mtz"],
     {"constraints": ["Do not run autobuild"]},
     ("predict_refine", False, False)),
    ("Solve by MR with phaser.", SEARCH, skip, ("mr_refine", True, False)),
    # allowed under a condition, or a statement of what was done: kept
    ("Solve the structure. Do not rebuild unless R-free stays above "
     "0.35.", ["seq.fa", "data.mtz"], None, ("predict_refine", False, True)),
    ("Solve by MR. No model building was done before.", SEARCH, None,
     ("mr_refine", True, True)),
    ("Solve the structure. No rebuilding has ever been done.",
     ["seq.fa", "data.mtz"], None, ("predict_refine", False, True)),
    ("Solve the structure. Do not rebuild now, only after initial "
     "refinement.", ["seq.fa", "data.mtz"], None,
     ("predict_refine", False, True)),
    ("Solve the structure. If R-free is below 0.25, do not rebuild.",
     ["seq.fa", "data.mtz"], None, ("predict_refine", False, True)),
    ("Solve the structure. Do not rebuild\nunless R-free stays high.",
     ["seq.fa", "data.mtz"], None, ("predict_refine", False, True)),
    ("3. **Primary Goal**: Solve the structure.\n6. **Special "
     "Instructions**: Do not rebuild\n   **unless** R-free stays above "
     "0.35.", ["seq.fa", "data.mtz"], None, ("predict_refine", False, True)),
    # only a part of the model is not to be rebuilt: kept
    ("Predict a model from sequence, then build the missing loops. Do "
     "not rebuild the well ordered regions.", ["seq.fa", "data.mtz"],
     None, ("predict_refine", False, True)),
    ("Solve the structure. Do not rebuild chain B.",
     ["seq.fa", "data.mtz"], None, ("predict_refine", False, True)),
    # (an outside review, 2026-12-29: whatever is named as what is
    # not rebuilt, other than the model as a whole, is a part)
    ("Predict a model from sequence, then build the missing loops. Do "
     "not rebuild the well ordered core.", ["seq.fa", "data.mtz"],
     None, ("predict_refine", False, True)),
    ("Solve the structure. Do not rebuild the ligand site.",
     ["seq.fa", "data.mtz"], None, ("predict_refine", False, True)),
    ("Solve the structure. Do not rebuild the N-terminal domain.",
     ["seq.fa", "data.mtz"], None, ("predict_refine", False, True)),
    # the model as a whole, or nothing named: taken out
    ("Solve the structure. Do not rebuild it at all.",
     ["seq.fa", "data.mtz"], None, ("predict_refine", False, False)),
    ("Solve the structure. Never rebuild anything.",
     ["seq.fa", "data.mtz"], None, ("predict_refine", False, False)),
    ("Solve the structure without rebuilding and stop.",
     ["seq.fa", "data.mtz"], None, ("predict_refine", False, False)),
    ("Solve the structure, no rebuilding, then validate.",
     ["seq.fa", "data.mtz"], None, ("predict_refine", False, False)),
    ("Solve the structure. No model building please.",
     ["seq.fa", "data.mtz"], None, ("predict_refine", False, False)),
    ("Solve the structure. Do not rebuild the whole model.",
     ["seq.fa", "data.mtz"], None, ("predict_refine", False, False)),
    # the rejection is itself denied: the rebuild is wanted
    ("Solve the structure from seq.fa and data.mtz. No rebuilding "
     "during initial refinement; fill missing loops afterwards.",
     ["seq.fa", "data.mtz"], None, ("predict_refine", False, True)),
    ("Solve the structure. Do not stop without rebuilding the model.",
     ["seq.fa", "data.mtz"], None, ("predict_refine", False, True)),
    ("Solve the structure. Do not rebuild. Stop if R-free rises.",
     ["seq.fa", "data.mtz"], None, ("predict_refine", False, False)),
    # a file name with a rebuild word in a constraint rejects nothing
    ("Solve the structure.", ["seq.fa", "data.mtz"],
     {"constraints": ["Write the result to autobuild_001.pdb"]},
     ("predict_refine", False, True)),
    # asked for: kept
    ("Solve the structure.", ["seq.fa", "data.mtz"], RULES,
     ("predict_refine", False, True)),
    ("Solve the structure. Do not rebuild by hand; run autobuild.",
     ["seq.fa", "data.mtz"], None, ("predict_refine", False, True)),
    ("Solve the structure. Do not rebuild.", ["seq.fa", "data.mtz"],
     {"constraints": ["Rebuild the model with autobuild"]},
     ("predict_refine", False, True)),
  ))
  # the other stages are as they were, in their order
  with_stage = plan_generator.generate_plan(
    user_advice = "Solve by MR with phaser.", available_files = SEARCH,
    directives = None, cycle_number = 0)
  without = plan_generator.generate_plan(
    user_advice = "Solve by MR with phaser. Do not rebuild.",
    available_files = SEARCH, directives = None, cycle_number = 0)
  assert [s.id for s in without.stages] == [
    s.id for s in with_stage.stages if s.id != "model_rebuilding"]


def test_a_rejected_rebuild_leaves_no_gate_that_rebuilds():
  """With the rebuild stage taken out, no stage keeps a gate
  condition whose action is to rebuild: the gate evaluator would make
  a hint to rebuild of it (an outside review, 2026-12-29: "Solve by
  MR. Do not rebuild." at R-free 0.39 after three cycles).  A plan
  that keeps its rebuild stage keeps the conditions."""
  def rebuild_gates(advice):
    plan = plan_generator.generate_plan(
      user_advice = advice, available_files = MODEL,
      directives = None, cycle_number = 0)
    return ("model_rebuilding" in [s.id for s in plan.stages],
            [gate for stage in plan.stages
             for gate in stage.gate_conditions
             if gate.get("action") == "try_rebuilding"])
  has_stage, gates = rebuild_gates("Solve by MR. Do not rebuild.")
  assert not has_stage and gates == [], (has_stage, gates)
  has_stage, gates = rebuild_gates("Solve by MR.")
  assert has_stage and gates, (has_stage, gates)
  print("  PASS: test_a_rejected_rebuild_leaves_no_gate_that_rebuilds")


def test_mr_words_take_time_in_proportion_to_the_text():
  """Twice the text takes about twice the time: every MR word is read
  by a clause of bounded length, and a long run of spaces is passed
  once.  (Measured as processor time; a long single line of MR words
  is the slowest input.)"""
  import time
  def seconds(repeats):
    text = "solve by mr " * repeats + " " * (6 * repeats)
    best = None
    for _ in range(3):
      start = time.process_time()
      plan_generator._mr_words_read(plan_generator._as_read(text))
      plan_generator._rejects_rebuild(text)
      taken = time.process_time() - start
      best = taken if best is None else min(best, taken)
    return best
  once, twice = seconds(2000), seconds(4000)
  assert twice < 3 * once + 0.05, (
    "2000 times: %.3f s, 4000 times: %.3f s" % (once, twice))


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
  test_a_request_for_mr_keeps_mr,
  test_the_directive_for_mr_is_a_request_for_mr,
  test_a_directive_for_mr_does_not_stand_against_a_refusal,
  test_without_a_request_for_mr_the_plan_is_as_before,
  test_mr_that_was_done_is_no_request,
  test_a_rejected_rebuild_takes_the_rebuild_stage_out,
  test_a_rejected_rebuild_leaves_no_gate_that_rebuilds,
  test_mr_words_take_time_in_proportion_to_the_text,
]


def run_all_tests():
  for fn in _TESTS:
    with the_real_classifier():
      fn()
  print("All %d tests passed." % len(_TESTS))
  return True


if __name__ == "__main__":
  p = f = 0
  for fn in _TESTS:
    try:
      with the_real_classifier():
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
