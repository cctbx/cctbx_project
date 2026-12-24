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

import traceback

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


_TESTS = [
  test_skip_programs,
  test_context_of_the_live_runs,
  test_context_without_skip_is_as_before,
  test_context_skip_in_a_constraint,
  test_rejected_rebuild_leaves_placement_as_before,
  test_a_rejected_rebuild_word_asks_for_no_rebuild,
  test_plan_of_the_live_runs,
  test_plan_of_the_live_runs_read_without_a_model,
]


def run_all_tests():
  for fn in _TESTS:
    fn()
  print("All %d tests passed." % len(_TESTS))
  return True


if __name__ == "__main__":
  p = f = 0
  for fn in _TESTS:
    try:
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
