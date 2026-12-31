"""
What the agent does with a user's advice, case by case.

Each case in advice_consequences_corpus.json gives the user's words
(and, where they matter, a README, the rewritten advice, a fixed reply
of the language model and facts about the input files) and the result
that is intended.  A case is followed to what the agent would do: the
stages of the plan, the programs the workflow engine offers after a
successful step, or the command after post-processing.  Most cases
(the space groups and the stops) end at the directives, where the
directive is itself the result: a later loss of the setting is not
seen by them.  The reply of the language model is written in the
case: empty where the user's words alone are to decide (every space
group in a sentence), elsewhere often wrong on purpose.  The result
shows what the agent makes of the words and the reply together.  It
is the result of extract_directives alone: the callers (the session,
the client) also read the advice by the rules and merge the two, and
that step is not followed here.

The intended result is written down by itself.  Whether a case comes
out right is recorded in advice_consequences_known.json, for the
commit of master named there and for the present code.  The rules:

- no case is wrong now that was right on that commit of master;
- a case that is wrong now is listed as wrong now;
- a case listed as wrong now is still wrong (when a change puts one
  right, the list is written again in the same change, with
  ``--record now``).

So a change to a reader of the advice shows every case it moves
between right and wrong, and a wording found later becomes a case
here.  A case that is listed as wrong is known only as wrong: one that
goes wrong in another way, or raises, is not shown.

Families of cases (every space group in several sentences; pairs of
space groups where one symbol begins with the other; a stop after each
of 12 programs; each way of giving a value to the R-free parameter; refusals
and requests of molecular replacement and of rebuilding) are made in
this file.  No language model and no PHENIX program is run.

The list also holds the number of cases of each kind, so that a kind
that loses cases is seen.

To write the lists again::

  libtbx.python tst_advice_consequences.py --record master <commit>
  libtbx.python tst_advice_consequences.py --record now

The first one is run in a checkout of that commit of master, with this
file, the corpus and the list copied into it; the commit is written
into the list and is not checked.  The list is then copied back here
and the second one is run here.  ``--report`` prints the count of
cases with each outcome.  All three read the agent that libtbx.python
imports, which is the code of the build's own tree and not
necessarily the tree this file is in: each prints the folder it was
read from.

After a change that puts cases right is merged, record master again:
until then a case that was put right and goes wrong again can be
listed as wrong now without failing the comparison with master.
"""

import json
import os
import shlex
import sys
import traceback
from unittest.mock import patch

_PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _PROJECT_ROOT not in sys.path:
  sys.path.insert(0, _PROJECT_ROOT)

try:
  from tests.tst_utils import the_real_classifier
except ImportError:
  from libtbx.langchain.tests.tst_utils import the_real_classifier

_HERE = os.path.dirname(os.path.abspath(__file__))
CORPUS_FILE = os.path.join(_HERE, "advice_consequences_corpus.json")
KNOWN_FILE = os.path.join(_HERE, "advice_consequences_known.json")

# The files of a case that names none, and the facts of the run that
# has refined once (for the programs offered after a refinement).
DEFAULT_FILES = ["model.pdb", "data.mtz"]
REFINED_FILES = ["refine_001.pdb", "refine_001_data.mtz"]
RESOLUTION = 2.0
R_FREE_AFTER_REFINE = 0.24
R_WORK_AFTER_REFINE = 0.20
SPACE_GROUP_SETTING = "crystal_symmetry.space_group="
# Every member of a family listed in one name (for the families made
# in this file).
ALL_OF_A_FAMILY = "*"
MADE_FAMILIES = ("space-group-named/", "space-group-pair/", "stop-after/",
                 "r-free-value/", "mr/", "rebuild/")

# A case of a family is named by the place of its words in the tuple:
# new words go at the end of a tuple.
#
# The sentences each of the 230 space groups is put into.  (The
# intended result of the fourth is the symbol alone.  The agent takes
# words after it into the symbol today, and
# test_words_after_a_space_group_leave_it_unread_as_before in
# tst_directive_extractor.py holds that reading: a change that mends
# the one changes the other.)
SPACE_GROUP_FRAMES = (
  "Refine in {}.",
  "Refine in space group {}.",
  "The space group is {}.",
  "Use space group {} for the refinement.",
  "Please refine the model in {} and validate it.",
  "space_group={}",
)
PAIR_SENTENCE = "Use space group {}, not {}."

# Programs by their full names, for the stops.
PROGRAMS_NAMED = (
  "phenix.xtriage", "phenix.phaser", "phenix.refine",
  "phenix.real_space_refine", "phenix.autobuild", "phenix.autosol",
  "phenix.ligandfit", "phenix.molprobity", "phenix.mtriage",
  "phenix.map_to_model", "phenix.dock_in_map",
  "phenix.predict_and_build",
)
STOP_SENTENCES = ("Stop after {}.", "Run {} and then stop.")
DENIED_STOP_SENTENCES = ("Do not stop after {}.", "Don't stop after {}.")

# The ways a value is given to the parameter for new R-free flags.
R_FREE_PARAMETER = "generate_rfree_flags"
VALUE_JOINS = ("=", " = ", " set to ", " is ", ": ")
TRUE_WORDS = ("True", "true", "yes", "on")
FALSE_WORDS = ("False", "false", "no", "off")
NEW_FLAGS_IN_COMMAND = "r_free_flags.generate=True"
NEW_FLAGS_SETTING = "r_free_flags.generate"
# The spellings of a value that PHIL reads as true, and as false.
PHIL_TRUE = ("true", "yes", "on", "1")
PHIL_FALSE = ("false", "no", "off", "0")

# Refusals and requests of molecular replacement and of rebuilding.
MR_STAGE = "molecular_replacement"
REBUILD_STAGE = "model_rebuilding"
MR_REFUSALS = (
  "Do not run MR.", "Do not run molecular replacement.",
  "Do not run Phaser.", "No MR.", "Skip MR.",
  "Skip molecular replacement.", "Don't do molecular replacement.",
  "The model is already placed; do not run phaser.",
)
MR_REQUESTS = (
  "Solve the structure by MR.",
  "Solve the structure by molecular replacement.",
  "Solve the structure with Phaser.",
  "Run molecular replacement with the search model.",
)
MR_ASKED_IN_REPLY = {
  "workflow_preferences": {"use_molecular_replacement": True}}
REFINEMENT_ALONE = "Refine the model."
REBUILD_REFUSALS = (
  "Do not rebuild.", "Do not rebuild the model.", "No rebuilding.",
  "Skip rebuilding.", "Don't rebuild the model.",
)
# (a part of the model is not to be rebuilt: the rest still is)
REBUILD_REFUSALS_OF_A_PART = (
  "Do not rebuild the well ordered core.", "Do not rebuild chain B.",
  "Do not rebuild the ligand site.",
)


def _modules():
  try:
    from libtbx.langchain.agent import directive_extractor
    from libtbx.langchain.agent import advice_preprocessor
    from libtbx.langchain.agent import plan_generator
    from libtbx.langchain.agent import workflow_state
    from libtbx.langchain.agent import command_builder
    from libtbx.langchain.agent import command_postprocessor
  except ImportError:
    from agent import directive_extractor
    from agent import advice_preprocessor
    from agent import plan_generator
    from agent import workflow_state
    from agent import command_builder
    from agent import command_postprocessor
  return (directive_extractor, advice_preprocessor, plan_generator,
          workflow_state, command_builder, command_postprocessor)


# ---------------------------------------------------------------------
# The cases
# ---------------------------------------------------------------------

def _space_group_reply(symbol):
  return {"program_settings": {"default": {"space_group": symbol}}}


def _frame_cases():
  """Each standard space group in each sentence, the model's reply
  silent: the group is read from the user's words."""
  from cctbx import sgtbx
  cases = []
  for frame_number, frame in enumerate(SPACE_GROUP_FRAMES):
    for number in range(1, 231):
      symbol = str(sgtbx.space_group_info(number=number))
      cases.append({
        "id": "space-group-named/frame-%d/%03d" % (frame_number, number),
        "words": frame.format(symbol),
        "reader": "model",
        "reply": {},
        "check": "space_group",
        "want": {"group": symbol},
      })
  return cases


def space_group_pairs():
  """(shorter, longer) symbols: for each standard symbol, its longest
  beginning that cctbx reads as another group."""
  from cctbx import sgtbx
  pairs = []
  for number in range(1, 231):
    full = str(sgtbx.space_group_info(number=number))
    parts = full.split()
    for cut in range(len(parts) - 1, 0, -1):
      beginning = " ".join(parts[:cut])
      try:
        other = sgtbx.space_group_info(beginning).type().number()
      except (RuntimeError, ValueError):
        continue
      if other != number:
        pairs.append((beginning, full))
        break
  return pairs


def _pair_cases():
  """"Use space group A, not B." with A the longer or the shorter
  symbol and the model's reply naming A or B: A is used."""
  cases = []
  for number, (short, long) in enumerate(space_group_pairs()):
    for asked in ("longer", "shorter"):
      want, avoid = (long, short) if asked == "longer" else (short, long)
      for reply in ("asked", "rejected"):
        cases.append({
          "id": "space-group-pair/%s-asked/reply-%s/%03d" % (
            asked, reply, number),
          "words": PAIR_SENTENCE.format(want, avoid),
          "reader": "model",
          "reply": _space_group_reply(
            want if reply == "asked" else avoid),
          "check": "space_group",
          "want": {"group": want},
        })
  return cases


# The stop conditions that would end a run before the program asked
# for, whatever their value
NO_OTHER_STOP = ["after_cycle", "max_refine_cycles"]


def _stop_cases():
  """A stop after a program named in full is a stop after that
  program (the program, and the mark that the stop was asked for:
  without it the program is only where the run goes next); a
  denied one is no stop: it leaves no stop condition of any kind."""
  cases = []
  for number, program in enumerate(PROGRAMS_NAMED):
    for form, sentence in enumerate(STOP_SENTENCES):
      cases.append({
        "id": "stop-after/asked-%d/%02d" % (form, number),
        "words": sentence.format(program), "reader": "rules",
        "check": "directive", "path": "stop_conditions",
        "want": {"holds": {"after_program": program,
                           "stop_after_requested": True},
                 "absent": NO_OTHER_STOP}})
    for form, sentence in enumerate(DENIED_STOP_SENTENCES):
      cases.append({
        "id": "stop-after/denied-%d/%02d" % (form, number),
        "words": sentence.format(program), "reader": "rules",
        "check": "directive", "path": "stop_conditions",
        "want": {"empty": True}})
  return cases


def _r_free_value_cases():
  """The parameter with a value, the model's reply silent: a true
  value makes new flags; a false one makes none for a file that has
  flags. (A false one for a file without flags is left out of the
  family: the corpus has two such cases, written by hand.)"""
  cases = []
  for flagged in (True, False):
    for join_number, join in enumerate(VALUE_JOINS):
      for asked, words in ((True, TRUE_WORDS), (False, FALSE_WORDS)):
        if not asked and not flagged:
          continue
        for word in words:
          cases.append({
            "id": "r-free-value/%s-%s/join-%d-%s" % (
              "asked" if asked else "refused",
              "flagged" if flagged else "no-flags", join_number, word),
            "words": "Refine with %s%s%s." % (
              R_FREE_PARAMETER, join, word),
            "reader": "model", "rewrite": "Refine the model.",
            "reply": {}, "mtz_has_rfree": flagged, "check": "command",
            "want": ({"has": [NEW_FLAGS_IN_COMMAND]} if asked
                     else {"lacks": [NEW_FLAGS_IN_COMMAND]})})
  return cases


def _mr_cases():
  """A refusal of molecular replacement keeps it out of the plan,
  whatever the model's reply says; a plain request puts it in."""
  cases = []
  for number, refusal in enumerate(MR_REFUSALS):
    for name, reply in (("silent", {}), ("asks", MR_ASKED_IN_REPLY)):
      cases.append({
        "id": "mr/refused-reply-%s/%02d" % (name, number),
        "words": refusal + " Refine the model.", "reader": "model",
        "reply": reply, "check": "stages", "want": {"lacks": [MR_STAGE]}})
  for number, request in enumerate(MR_REQUESTS):
    cases.append({
      "id": "mr/asked/%02d" % number,
      "words": request + " Then refine.", "reader": "rules",
      "check": "stages", "want": {"has": [MR_STAGE]}})
  return cases


def _rebuild_cases():
  """After molecular replacement the model is rebuilt unless the
  user refuses it; refusing it for a part is not refusing it.  The
  same refusals beside a refinement alone: there the molecular
  replacement, which other words of the text can lose, decides
  nothing."""
  cases = []
  for number, refusal in enumerate(REBUILD_REFUSALS):
    cases.append({
      "id": "rebuild/refused/%02d" % number,
      "words": MR_REQUESTS[0] + " " + refusal, "reader": "rules",
      "check": "stages",
      "want": {"has": [MR_STAGE], "lacks": [REBUILD_STAGE]}})
    cases.append({
      "id": "rebuild/refused-beside-refinement/%02d" % number,
      "words": REFINEMENT_ALONE + " " + refusal, "reader": "rules",
      "check": "stages", "want": {"lacks": [REBUILD_STAGE]}})
  for number, refusal in enumerate(REBUILD_REFUSALS_OF_A_PART):
    cases.append({
      "id": "rebuild/refused-for-a-part/%02d" % number,
      "words": MR_REQUESTS[0] + " Rebuild the model. " + refusal,
      "reader": "rules", "check": "stages",
      "want": {"has": [MR_STAGE, REBUILD_STAGE]}})
    cases.append({
      "id": "rebuild/refused-for-a-part-beside-refinement/%02d" % number,
      "words": REFINEMENT_ALONE + " Rebuild the model. " + refusal,
      "reader": "rules", "check": "stages",
      "want": {"has": [REBUILD_STAGE]}})
  return cases


def all_cases():
  with open(CORPUS_FILE, encoding="utf-8") as f:
    cases = list(json.load(f)["cases"])
  return (cases + _frame_cases() + _pair_cases() + _stop_cases()
          + _r_free_value_cases() + _mr_cases() + _rebuild_cases())


# ---------------------------------------------------------------------
# From a case to what the agent would do
# ---------------------------------------------------------------------

def _directives_of(case):
  (extractor, preprocessor) = _modules()[:2]
  if "directives" in case:
    return json.loads(json.dumps(case["directives"]))
  words = case["words"]
  raw = preprocessor.combine_raw_advice(words, case.get("readme"))
  if case.get("reader", "rules") == "rules":
    return extractor.extract_directives_simple(words, raw_advice=raw)
  with patch.object(extractor, "_call_llm",
                    return_value=json.dumps(case.get("reply") or {})):
    return extractor.extract_directives(
      case.get("rewrite", words), raw_advice=raw,
      original_files=case.get("files"))


def _plan_of(case, directives):
  plan_generator = _modules()[2]
  return plan_generator.generate_plan(
    available_files=case.get("files", DEFAULT_FILES),
    user_advice=case["words"], directives=directives)


def _stages(case, directives):
  return [stage.id for stage in _plan_of(case, directives).stages]


def _offered_after_refinement(case, directives):
  """The programs the workflow engine offers when xtriage and one
  refinement have succeeded."""
  workflow_state = _modules()[3]
  files = case.get("files", DEFAULT_FILES) + REFINED_FILES
  history = [
    dict(program="phenix.xtriage",
         command="phenix.xtriage data.mtz", result="SUCCESS: done",
         analysis={"resolution": RESOLUTION}),
    dict(program="phenix.refine",
         command="phenix.refine model.pdb data.mtz",
         result="SUCCESS: done", output_files=REFINED_FILES,
         analysis={"r_free": R_FREE_AFTER_REFINE,
                   "r_work": R_WORK_AFTER_REFINE,
                   "resolution": RESOLUTION})]
  state = workflow_state.detect_workflow_state(
    history, files, directives=directives,
    session_info={"user_advice": case["words"]}, files_local=False)
  assert state["state"] != "unknown", "the workflow engine gave no state"
  return state["valid_programs"]


def _command(case, directives):
  """The phenix.refine command after the settings from the advice
  are added and the builder has taken out what it removed."""
  (builder_module, postprocessor) = _modules()[4:6]
  program = "phenix.refine"
  text = case.get("rewrite", case["words"])
  flagged = case.get("mtz_has_rfree", True)
  files = {"data_mtz": "data.mtz", "model": "model.pdb"}
  context = builder_module.CommandContext(
    experiment_type="xray", directives=directives, files_local=False,
    workflow_state="xray_refined", best_files=files,
    categorized_files=dict((key, [name]) for key, name in files.items()),
    mtz_rfree_map={} if flagged is None else {"data.mtz": flagged},
    input_mtz_has_rfree=flagged)
  builder = builder_module.CommandBuilder()
  first = builder.build(program, list(files.values()), context)
  assert first and "data.mtz" in first, "no command was built"
  # (no data file is read: one of that name left in the working
  # folder would decide which space group stays in the command)
  with patch.object(postprocessor, "_read_data_cell_and_sg",
                    return_value=(None, None)):
    processed, added = postprocessor.postprocess_command(
      first, program_name=program, user_advice=text,
      directives=directives, return_injected=True,
      bad_inject_params=set())
  return _with_one_spelling(
    builder.without_removed_settings(processed, added)[0])


def _with_one_spelling(command):
  """The command with every value of a setting for new R-free flags
  written True or False, whichever spelling it had.  A command that
  sets new flags both ways, or to a value that is neither, is no
  command to compare."""
  words = []
  values = set()
  for word in shlex.split(command):
    name, equals, value = word.partition("=")
    if equals and name.endswith(NEW_FLAGS_SETTING):
      assert value.lower() in PHIL_TRUE + PHIL_FALSE, (
        "no value that PHIL reads as true or false: %s" % word)
      word = name + (
        "=True" if value.lower() in PHIL_TRUE else "=False")
      values.add(word.partition("=")[2])
    words.append(word)
  assert len(values) < 2, (
    "new R-free flags are set both ways: %s" % command)
  return " ".join(shlex.quote(word) for word in words)


def _groups_in(command):
  """The space-group symbols of the command, as written in it."""
  return [word[len(SPACE_GROUP_SETTING):]
          for word in shlex.split(command)
          if word.startswith(SPACE_GROUP_SETTING)]


def _at(directives, path):
  value = directives
  for key in path.split("."):
    if not isinstance(value, dict) or key not in value:
      return None
    value = value[key]
  return value


def observed(case):
  """What the case comes to: a list (stages, programs, symbols of
  space groups), a text (a command) or a value."""
  check = case["check"]
  if check == "validated":
    extractor = _modules()[0]
    return _at(extractor.validate_directives(
      json.loads(json.dumps(case["directives"]))), case["path"])
  directives = _directives_of(case)
  if check == "stages":
    return _stages(case, directives)
  if check == "offered_after_refinement":
    return _offered_after_refinement(case, directives)
  if check == "command":
    return _command(case, directives)
  if check == "command_space_groups":
    return _groups_in(_command(case, directives))
  if check == "space_group":
    return _at(directives, "program_settings.default.space_group")
  if check == "directive":
    return _at(directives, case["path"])
  raise AssertionError("unknown check %r" % check)


def _same_group(symbol, wanted):
  from cctbx import sgtbx
  if not symbol:
    return False
  try:
    return (sgtbx.space_group_info(symbol).group()
            == sgtbx.space_group_info(wanted).group())
  except (RuntimeError, ValueError):
    return False


def faults_of(seen, want):
  """Why what was seen is not what is wanted: a list, empty when it
  is."""
  faults = []
  for item in want.get("has", ()):
    if item not in seen:
      faults.append("lacks %r" % item)
  if "has_one_of" in want and not any(
      one in seen for one in want["has_one_of"]):
    faults.append("has none of %r" % (want["has_one_of"],))
  for item in want.get("lacks", ()):
    if item in seen:
      faults.append("has %r" % item)
  if "equals" in want and seen != want["equals"]:
    faults.append("is not %r" % (want["equals"],))
  if want.get("empty") and seen:
    faults.append("is not empty")
  for key in want.get("none_set", ()):
    if seen and seen.get(key):
      faults.append("%s is set" % key)
  for key, value in sorted(want.get("holds", {}).items()):
    if not seen or seen.get(key) != value:
      faults.append("%s is not %r" % (key, value))
  for key in want.get("absent", ()):
    if seen and key in seen:
      faults.append("%s is there" % key)
  if "group" in want and not _same_group(seen, want["group"]):
    faults.append("is not the group %s" % want["group"])
  if "groups" in want and not (
      len(seen) == len(want["groups"]) and all(
        _same_group(one, wanted)
        for one, wanted in zip(seen, want["groups"]))):
    faults.append("are not the groups %s" % (want["groups"],))
  return faults


def outcome(case):
  """(right, text): text says what was seen when it is not right."""
  try:
    seen = observed(case)
    faults = faults_of(seen, case["want"])
  except Exception as e:
    return False, "%s: %s" % (e.__class__.__name__, str(e)[:200])
  if faults:
    return False, "%s; seen: %s" % ("; ".join(faults), str(seen)[:300])
  return True, ""


def wrong_cases(cases):
  """{id: text} of the cases that do not come out as intended."""
  wrong = {}
  with the_real_classifier():
    for case in cases:
      right, text = outcome(case)
      if not right:
        wrong[case["id"]] = text
  return wrong


# ---------------------------------------------------------------------
# The recorded lists
# ---------------------------------------------------------------------

def _family_of(case_id):
  return case_id.rsplit("/", 1)[0]


def listed(names, ids):
  """The ids that a recorded list names (a family ending in "/*" is
  all of its members)."""
  found = set()
  for name in names:
    if name.endswith("/" + ALL_OF_A_FAMILY):
      family = name[:-len("/" + ALL_OF_A_FAMILY)]
      members = [one for one in ids if _family_of(one) == family]
      assert members, "no case in the family %s" % family
      found.update(members)
    else:
      assert name in ids, "no case named %s" % name
      found.add(name)
  return found


def as_list(wrong_ids, ids):
  """The shortest list of names for these ids: a family that is wrong
  in every member is one name."""
  by_family = {}
  for one in ids:
    by_family.setdefault(_family_of(one), []).append(one)
  names = []
  for family in sorted(by_family):
    members = by_family[family]
    wrong = [one for one in members if one in wrong_ids]
    if family.startswith(MADE_FAMILIES) and len(wrong) == len(members):
      names.append(family + "/" + ALL_OF_A_FAMILY)
    else:
      names.extend(sorted(wrong))
  return names


def known():
  with open(KNOWN_FILE, encoding="utf-8") as f:
    return json.load(f)


def sizes_of(ids):
  """{first part of the name: number of cases}"""
  sizes = {}
  for one in ids:
    group = one.split("/")[0]
    sizes[group] = sizes.get(group, 0) + 1
  return sizes


def _agent_folder():
  return os.path.dirname(os.path.abspath(_modules()[0].__file__))


def _record(which=None, commit=None):
  print("agent read from %s" % _agent_folder())
  cases = all_cases()
  ids = [case["id"] for case in cases]
  record = known() if os.path.exists(KNOWN_FILE) else {
    "master_commit": "", "wrong_on_master": [], "wrong_now": []}
  if which not in ("now", "master") or (which == "master") != bool(commit):
    raise SystemExit(
      "usage: --record now, or --record master <commit of master>")
  names = as_list(set(wrong_cases(cases)), ids)
  if which == "master":
    record["wrong_on_master"] = names
    record["master_commit"] = commit
  else:
    record["wrong_now"] = names
    record["cases"] = sizes_of(ids)
  with open(KNOWN_FILE, "w", encoding="utf-8") as f:
    json.dump(record, f, indent=1, sort_keys=True)
    f.write("\n")
  print("%d names written for %s" % (len(names), which))


def _report():
  print("agent read from %s" % _agent_folder())
  cases = all_cases()
  ids = [case["id"] for case in cases]
  record = known()
  on_master = listed(record["wrong_on_master"], ids)
  now = wrong_cases(cases)
  counts = {"right on both": 0, "better than master": 0,
            "wrong on both": 0, "worse than master": 0}
  for one in ids:
    if one in now:
      label = ("wrong on both" if one in on_master
               else "worse than master")
    else:
      label = ("better than master" if one in on_master
               else "right on both")
    counts[label] += 1
    if label in ("worse than master", "better than master"):
      print("%s: %s %s" % (label, one, now.get(one, "")))
  print("master is %s" % record["master_commit"])
  for label in ("right on both", "better than master", "wrong on both",
                "worse than master"):
    print("%6d %s" % (counts[label], label))


# ---------------------------------------------------------------------
# The tests
# ---------------------------------------------------------------------

def test_the_corpus_is_well_formed():
  cases = all_cases()
  ids = [case["id"] for case in cases]
  assert len(ids) == len(set(ids)), "a name is used twice"
  for case in cases:
    for key in ("id", "words", "check", "want"):
      assert key in case or (
        key == "words" and case["check"] == "validated"), (
        case.get("id"), key)
  record = known()
  assert record["master_commit"]
  listed(record["wrong_on_master"], ids)
  listed(record["wrong_now"], ids)


def test_no_case_is_listed_worse_than_master():
  ids = [case["id"] for case in all_cases()]
  record = known()
  worse = (listed(record["wrong_now"], ids)
           - listed(record["wrong_on_master"], ids))
  assert not worse, (
    "listed as wrong now, right on master %s: %s" % (
      record["master_commit"], sorted(worse)))


def test_every_case_comes_out_as_recorded():
  cases = all_cases()
  ids = [case["id"] for case in cases]
  expected = listed(known()["wrong_now"], ids)
  now = wrong_cases(cases)
  new = sorted(set(now) - expected)
  assert not new, "%d cases are wrong and not listed: %s" % (
    len(new), "; ".join("%s (%s)" % (one, now[one]) for one in new[:5]))
  mended = sorted(expected - set(now))
  assert not mended, (
    "%d cases listed as wrong now are right: write the list again "
    "(--record now): %s" % (len(mended), mended[:5]))


def test_the_families_have_their_sizes():
  # (a family that lost members would pass every other test)
  sizes = sizes_of([case["id"] for case in all_cases()])
  recorded = known()["cases"]
  assert sizes == recorded, (
    "the numbers of cases are not the recorded ones (--record now "
    "writes them again): %s" % sorted(
      (group, recorded.get(group), sizes.get(group))
      for group in set(sizes) | set(recorded)
      if sizes.get(group) != recorded.get(group)))


_TESTS = [
  test_the_corpus_is_well_formed,
  test_no_case_is_listed_worse_than_master,
  test_every_case_comes_out_as_recorded,
  test_the_families_have_their_sizes,
]


def run_all_tests():
  for fn in _TESTS:
    fn()
  print("All %d tests passed." % len(_TESTS))
  return True


if __name__ == "__main__":
  if sys.argv[1:2] == ["--record"]:
    _record(*sys.argv[2:4])
    raise SystemExit(0)
  if sys.argv[1:2] == ["--report"]:
    _report()
    raise SystemExit(0)
  p = f = 0
  only = sys.argv[1:]
  unknown = set(only) - set(fn.__name__ for fn in _TESTS)
  if unknown:
    raise SystemExit("no such test: %s" % ", ".join(sorted(unknown)))
  for fn in _TESTS:
    if only and fn.__name__ not in only:
      continue
    try:
      fn()
      print("  PASS: %s" % fn.__name__)
      p += 1
    except Exception as e:
      print("  FAIL: %s -- %s: %s" % (
        fn.__name__, e.__class__.__name__, str(e)[:600]))
      traceback.print_exc()
      f += 1
  print("\n%d passed, %d failed" % (p, f))
  if f:
    raise SystemExit(1)
  print("OK")
