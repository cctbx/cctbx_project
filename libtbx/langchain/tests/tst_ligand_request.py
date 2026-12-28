"""One reading of what the user says of fitting a ligand.

The user's own words are read once, in the directive extractor
(intent_classifier.ligand_request), and what was read is carried in
the directives (workflow_preferences["ligand_request"]): whether a fit
is asked for or declined, which ligand is asked for, and which are
declined.  The plan generator and the BUILD step go by that, and read
the text they are given only where the directives do not have it (an
older session).

The fault: the plan generator and the BUILD step each read the text
that a language model had made of the advice, each with its own
grammar.  A refusal in the user's words could be gone from that text
('Do not fit "ATP.pdb" into the density.' was rewritten to "fit
ligand(s) into the density, excluding ATP.pdb", a request), a file
that the user named became a residue code ("Fit ATP (ATP.pdb)"), and
where the two grammars differed the builder chose a ligand file by
itself, which could be the one that was declined.

The pairs of ligand_request_live_pairs.json are the words of 20
requests and what the language model of the PHENIX AI server made of
them on 2026-12-26.  The directives are made by the real
extract_directives_simple and extract_directives (the reply of the
language model is stood in for by what the server returned), the
plans by the real generate_plan, the programs offered and the
commands by the real PERCEIVE, PLAN and BUILD steps.  No program and
no language model is run.
"""
from __future__ import absolute_import, division, print_function
import copy
import json
import os

from libtbx.langchain.tests.tst_utils import (
  assert_equal, assert_true, run_tests_with_fail_fast)
from libtbx.langchain.agent import directive_extractor as de
from libtbx.langchain.agent import graph_nodes
from libtbx.langchain.agent import intent_classifier as ic
from libtbx.langchain.agent import plan_generator as pg
from libtbx.langchain.agent.advice_preprocessor import (
  combine_raw_advice, users_own_words)
from libtbx.langchain.agent.raw_advice_scanner import without_file_names
from libtbx.langchain.agent.workflow_state import _categorize_files

FIT = "phenix.ligandfit"
PROTEIN, DATA = "/w/protein.pdb", "/w/data.mtz"
ATP, NAD, FAD = "/w/ATP.pdb", "/w/ligand_NAD.pdb", "/w/ligand_FAD.pdb"
REFINED = "/w/refine_001/refine_001_001"
BASE = [PROTEIN, DATA, REFINED + ".pdb", REFINED + ".mtz"]
TWO = BASE + [ATP, NAD]
THREE = BASE + [ATP, NAD, FAD]
BEST = {"ligand_pdb": ATP}
NAMES = ["data.mtz", "protein.pdb", "ATP.pdb", "ligand_NAD.pdb"]
FIELD = "ligand_request"

with open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                       "ligand_request_live_pairs.json"),
          "r", encoding="utf-8") as _f:
  PAIRS = json.load(_f)["pairs"]


def _as_the_client_sends(words):
  """The user's words as they reach the extractor: with the heading
  that the client puts before them."""
  return combine_raw_advice(words, None)


def _directives(pair, model=False):
  """The directives for a live pair: by the rules, or with a language
  model whose reply is what the server returned for the pair."""
  raw = _as_the_client_sends(pair["user"])
  if not model:
    return de.extract_directives_simple(pair["rewrite"], raw_advice=raw)
  real = de._call_llm
  de._call_llm = lambda prompt, provider, model, log: json.dumps(
    pair["server_directives"])
  try:
    return de.extract_directives(
      pair["rewrite"], provider="openai", log_func=lambda x: None,
      raw_advice=raw, original_files=list(NAMES))
  finally:
    de._call_llm = real


def _request(directives, carried=True):
  """What the directives carry of the ligand request (a dict).
  carried=None: {} where they carry none (neither the user's words
  nor the text given say anything of a ligand)."""
  request = ((directives or {}).get("workflow_preferences") or {}).get(FIELD)
  if carried is None and request is None:
    return {}
  assert_true(isinstance(request, dict), "no %s in %r" % (FIELD, directives))
  return request


def _skipped(directives):
  return FIT in (((directives or {}).get("workflow_preferences") or {})
                 .get("skip_programs") or [])


def _ligand(text, directives, files=TWO, best=BEST):
  """The ligand= of the phenix.ligandfit command that BUILD makes."""
  session_info = {"experiment_type": "xray"}
  if best:
    session_info["best_files"] = dict(best)
  state = dict(
    session_info=session_info, available_files=list(files),
    workflow_state=dict(
      state="xray_refined", experiment_type="xray",
      valid_programs=[FIT, "STOP"],
      categorized_files=_categorize_files(list(files), files_local=False)),
    history=[], directives=copy.deepcopy(directives or {}), cycle_number=4,
    files_local=False, attempt_number=0, user_advice=text,
    previous_attempts=[], bad_inject_params={},
    intent=dict(program=FIT, files={}, strategy={}))
  command = graph_nodes.build(state).get("command") or ""
  assert_true(command.startswith(FIT + " "), "%r %r" % (text, command))
  ligands = [w[len("ligand="):] for w in command.split()
             if w.startswith("ligand=")]
  assert_equal(len(ligands), 1, "%r %r" % (text, command))
  return ligands[0]


def _builders_choice(files=TWO, best=BEST):
  """What the builder takes for an advice that names no ligand."""
  return _ligand("Refine the model.", {}, files=files, best=best)


def _offered(text, directives):
  """The programs offered after a refinement, in a session with two
  ligand files, by the real PERCEIVE and PLAN steps (rules only)."""
  history = [
    {"program": "phenix.xtriage", "command": "phenix.xtriage " + DATA,
     "result": "SUCCESS: done", "analysis": {}},
    {"program": "phenix.refine",
     "command": "phenix.refine %s %s output.prefix=refine_001" % (
       PROTEIN, DATA),
     "result": "SUCCESS: done\nR-work: 0.2300\nR-free: 0.2800",
     "analysis": {"r_free": .28, "r_work": .23}}]
  state = dict(
    available_files=TWO + ["/w/refine_001/refine_001_data.mtz"],
    history=history, cycle_number=3,
    session_info={"experiment_type": "xray", "best_files": dict(BEST)},
    user_advice=text, directives=copy.deepcopy(directives), log_text="",
    max_cycles=20, attempt_number=0, previous_attempts=[],
    bad_inject_params={}, files_local=False, session_resolution=2.0,
    abort_on_red_flags=False, abort_on_warnings=False,
    use_rules_only=True, provider="google")
  out = graph_nodes.plan(graph_nodes.perceive(state))
  return out["workflow_state"]["valid_programs"]


def _stages(text, directives):
  plan = pg.generate_plan(
    available_files=list(NAMES), user_advice=text, directives=directives,
    data_characteristics={"model_is_placed": True})
  return [s.id for s in plan.stages]


def _expected_ligand(pair, files):
  return {"ATP": "ATP", "FILE": ATP,
          "BUILDER": _builders_choice(files=files)}[pair["ligand"]]


def test_the_parse_alone():
  """The one reading (intent_classifier.ligand_request) of the words
  alone and of the user's part of every live pair: the decision, the
  ligand that is asked for (the residue code, or the session's file
  where the file is named), and no ligand where the words name none
  or decline the fit.  With two and with three ligand files."""
  print("Test: the_parse_alone")
  for ligands in ([ATP, NAD], [ATP, NAD, FAD]):
    for text, expected in WORDS_ALONE:
      r = ic.ligand_request(text, ligands, ATP)
      assert_equal((r.decision, r.ligand), (ic.ASKED, expected), repr(text))
      assert_equal(r.instead, None, repr(text))
    for text in NOTHING_NAMED:
      r = ic.ligand_request(text, ligands, ATP)
      assert_equal((r.decision, r.ligand, r.instead, r.declined),
                   (None, None, None, ()), repr(text))
    for text in UNDER_A_CONDITION:
      r = ic.ligand_request(text, ligands, ATP)
      assert_equal((r.decision, r.ligand, r.instead, r.declined),
                   (None, None, None, ()), repr(text))
    # the two forms that are plain refusals decline what they name
    for text in ("Do not, under any circumstances, fit NAD.",
                 "Please do not fit NAD at all."):
      r = ic.ligand_request(text, ligands, ATP)
      assert_equal((r.decision, r.ligand, r.instead),
                   (ic.DECLINED, None, None), repr(text))
      assert_equal(tuple(r.declined_codes), ("NAD",), repr(text))
    for pair in PAIRS:
      words = users_own_words(_as_the_client_sends(pair["user"]))
      assert_equal(words, pair["user"].strip())
      r = ic.ligand_request(words, ligands, ATP)
      assert_equal(r.decision, pair["decision"], repr(words))
      assert_equal(r.ligand, {"ATP": "ATP", "FILE": ATP}.get(
        pair["ligand"]), repr(words))
      assert_equal(r.instead, None, repr(words))
  print("  PASSED")


def test_what_is_declined_and_what_is_fitted_instead():
  """A refusal names what it declines: a residue code, or a file by
  its name as written.  A file of the session is declined by that
  name (with the folders that are written) or by a declined code
  that is a word of its name.  Where the fit is not declined and no
  ligand is named, the file to fit is the preferred one that is not
  declined, else the last listed.  A fit that is declined has no
  ligand and none instead."""
  print("Test: what_is_declined_and_what_is_fitted_instead")
  old = "/old/ligand_NAD.pdb"
  for text, files, decision, codes, declined, instead in (
      ("Fit the ligand. Do not fit NAD.", [ATP, NAD], ic.ASKED,
       ("NAD",), (NAD,), ATP),
      ("Fit the ligand. Do not fit NAD.", [NAD, ATP, FAD], ic.ASKED,
       ("NAD",), (NAD,), ATP),
      ("Fit the ligand. Do not fit ligand_NAD.pdb.", [ATP, NAD, old],
       ic.ASKED, (), (NAD, old), ATP),
      ('Fit the ligand. Do not fit "/w/ligand_NAD.pdb".', [ATP, NAD, old],
       ic.ASKED, (), (NAD,), ATP),
      ("Fit the ligand. Do not fit /old/ligand_NAD.pdb.", [old, NAD],
       ic.ASKED, (), (old,), NAD),
      ("Fit the ligand. Do not fit NAD.", [ATP, "/w/ligand_NADH.pdb"],
       ic.ASKED, ("NAD",), (), None),
      # (a code outside the words for a ligand: the fit is not
      # declined, its file is)
      ("Do not fit GDP.", [ATP, "/w/GDP.pdb"], None, ("GDP",),
       ("/w/GDP.pdb",), ATP),
      # (ADP by the words "ligand code": the fit is declined, as
      # for "Do not fit ADP.")
      ("Do not fit ligand code ADP.", [ATP, "/w/ADP.pdb"], ic.DECLINED,
       ("ADP",), ("/w/ADP.pdb",), None),
      ("Skip the GDP ligand.", [ATP, "/w/GDP.pdb"], None, ("GDP",),
       ("/w/GDP.pdb",), ATP),
      # a file whose name has no word for a ligand, a file on a
      # drive, a code that is a word of a name with dots
      ("Fit the ligand. Do not fit GDP.cif.", [ATP, "/w/GDP.cif"], ic.ASKED,
       (), ("/w/GDP.cif",), ATP),
      ("Do not fit GDP.cif.", [ATP, "/w/GDP.cif"], None,
       (), ("/w/GDP.cif",), ATP),
      ("Do not fit C:\\lig\\ATP.pdb. Fit the ligand.",
       ["C:\\lig\\ATP.pdb", "D:\\lig\\ATP.pdb"], ic.ASKED,
       (), ("C:\\lig\\ATP.pdb",), "D:\\lig\\ATP.pdb"),
      ("Fit the ligand. Do not fit NAD.", [ATP, "/w/ligand.NAD.pdb.gz"],
       ic.ASKED, ("NAD",), ("/w/ligand.NAD.pdb.gz",), ATP),
      # a file that is declined is not fitted by the code in its
      # name, and a file with a declined code in its name is not
      # fitted
      ("Fit ATP.pdb. Do not fit ATP.pdb.", [ATP, NAD], ic.ASKED,
       (), (ATP,), NAD),
      ("Fit ATP.pdb. Do not fit ATP.", [ATP, NAD], ic.ASKED,
       ("ATP",), (ATP,), NAD),
      ("Fit GDP.cif. Do not fit GDP.cif.", [ATP], None, (), (), None),
      # the only ligand file is declined: none is left to name
      ("Fit the ligand. Do not fit NAD.", [NAD], ic.ASKED, ("NAD",),
       (NAD,), None),
      # the fit as a whole is declined
      ("Do not fit NAD.", [ATP, NAD], ic.DECLINED, ("NAD",), (NAD,), None),
      ('Do not fit "ATP.pdb" into the density.', [ATP, NAD], ic.DECLINED,
       (), (ATP,), None),
      ("Do not fit the ligand.", [ATP, NAD], ic.DECLINED, (), (), None),
      # what is put off or made to depend on something declines
      # nothing
      ("Do not fit NAD yet.", [ATP, NAD], None, (), (), None),
      ("Do not fit GDP unless the density is clear.", [ATP, "/w/GDP.pdb"],
       None, (), (), None)):
    r = ic.ligand_request(text, files, ATP)
    assert_equal((r.decision, r.declined_codes, r.declined_files, r.instead),
                 (decision, codes, declined, instead), repr(text))
    assert_equal(r.ligand, None, repr(text))
    assert_equal(r.declined, codes + declined, repr(text))
  # a fit that is declined has no ligand, whatever else the text
  # names (three characters that may be a residue code, a file)
  for text in ("Do not fit the ligand. Fit HEM.",
               "Do not fit ADP. Fit HEM.",
               "Do not fit NAD. The ligand is SO4.",
               "Do not fit NAD. The ligand is too small.",
               "Do not fit ATP. The ligand is ATP.pdb.",
               "Do not fit ADP. Refine the model.",
               "Do not fit ADP. Fit the map."):
    r = ic.ligand_request(text, [ATP, NAD], ATP)
    assert_equal((r.decision, r.ligand), (ic.DECLINED, None), repr(text))
  # a sentence that names a file to fit keeps the refusal of another
  # ligand from declining the fit as a whole, in either order and
  # with the names of the files or without them (an outside review,
  # 2026-12-28): the file is the ligand, not the preferred one
  GDP, NADCIF = "/w/GDP.pdb", "/w/NAD.cif"
  for text, codes, names in (
      ("Do not fit ADP. Fit GDP.pdb.", ["ADP"], []),
      ("Fit GDP.pdb. Do not fit NAD.cif.", [], ["NAD.cif"]),
      ("Do not fit NAD.cif. Fit GDP.pdb.", [], ["NAD.cif"]),
      ("Do not fit ADP. Please fit GDP.pdb.", ["ADP"], [])):
    r = ic.ligand_request(text, [ATP, GDP, NADCIF], ATP)
    assert_equal((r.decision, r.ligand, list(r.declined_codes),
                  list(r.declined_names)), (None, GDP, codes, names),
                 repr(text))
    assert_equal(ic.ligand_request(without_file_names(text)).decision,
                 None, repr(text))
    d = de.extract_directives_simple(text, raw_advice=text)
    assert_true(FIT not in d.get("workflow_preferences", {}).get(
      "skip_programs", []), repr(text))
  # ... a refusal alone still declines it, and so does one beside a
  # sentence that names no file to fit
  for text in ("Do not fit NAD.", "Do not fit NAD.cif.",
               "Do not fit ADP. Refine GDP.pdb.",
               "Do not fit the ligand. Fit GDP.pdb.",
               "Do not fit ADP. The ligand is GDP.pdb.",
               # (only an order names a file to fit: a review,
               # 2026-12-28)
               "Do not fit ATP. We fit GDP.pdb previously.",
               "Do not fit ADP. I would fit GDP.pdb."):
    assert_equal(ic.ligand_request(text, [ATP, GDP, NADCIF], ATP).decision,
                 ic.DECLINED, repr(text))
  # after an order, "with no" sets something else aside as "without"
  # does: the file is still named (an outside review, 2026-12-28)
  for words in ("without waters", "with no waters"):
    text = "Run ligandfit. Fit ligand_NAD.pdb %s. Do not fit FAD." % words
    r = ic.ligand_request(text, [ATP, NAD, "/w/ligand_FAD.pdb"], ATP)
    assert_equal((r.decision, r.ligand), (ic.ASKED, NAD), repr(text))
  for text in ("Place ATP with no restraints, then stop.",
               "Fit ATP with no waters."):
    assert_equal(ic.ligand_request(text).decision, ic.ASKED, repr(text))
  # a sentence that is unclear only by a word that sets something
  # aside still names its ligand: an older session's BUILD fits it,
  # as it did (a review, 2026-12-28)
  said = "Refine the protein without NCS, then fit ATP."
  r = ic.ligand_request(said, [ATP, NAD], NAD)
  assert_equal((r.decision, r.ligand), (None, "ATP"), said)
  command = _command(said, {}, BASE + [NAD], best={"ligand_pdb": NAD})
  assert_equal([w for w in command.split() if w.startswith("ligand=")],
               ["ligand=ATP"], said)
  for said in ("Do not fit NAD, fit NAD.", "Do not fit ATP yet.",
               "Rather than fit ATP.pdb, fit ATP into the density.",
               "Refine without NCS and fit the ligand."):
    assert_equal(ic.ligand_request(said, [ATP, NAD], NAD).ligand, None, said)
  # ... and only there
  for text in ("Fit no ligand.", "We fit the ligand with no success."):
    assert_true(ic.ligand_request(text).decision != ic.ASKED, repr(text))
  # the same ligand declined and asked for: no ligand is named
  r = ic.ligand_request("Do not fit ADP. Fit ADP.", [ATP, "/w/ADP.pdb"], ATP)
  assert_equal((r.decision, r.ligand, r.instead), (ic.ASKED, None, ATP))
  print("  PASSED")


def test_where_the_ligand_is_named():
  """The places at which a ligand is named, their order, and the
  files: what the BUILD step's own reader gave (the rows of
  tst_ligand_file_named.py), from the one reading."""
  print("Test: where_the_ligand_is_named")
  gdp = "/w/GDP.cif"
  for text, files, expected in (
      # the patterns in their order, each over the whole text
      ("Fit GDP. The ligand is NAD.", [ATP], "NAD"),
      ("The HEM ligand; ligand code FAD.", [ATP], "FAD"),
      ("Fit GDP, then fit NAD.", [ATP], "GDP"),
      ("Fit the map, then fit NAD.", [ATP], "NAD"),
      ("NAD into the pocket.", [ATP], "NAD"),
      # a colon with which the ligand is named ends no sentence
      ("ligand type: SO4", [ATP], "SO4"),
      ("Ligand code: ATP", [ATP], "ATP"),
      ("ligand is: ATP.pdb", [ATP], ATP),
      # a word that declines counts in its phrase only
      ("The ligand is not ADP, the ligand is ATP.", [ATP], "ATP"),
      ("Fit ATP, do not fit ADP.", [ATP], "ATP"),
      ("Do not fit GDP, fit XYZ.", [ATP], "XYZ"),
      ("This is not code ADP ligand.", [ATP], None),
      ("Instead of GDP fit ATP.pdb.", [ATP], None),
      ("Do nothing except fit ATP yet.", [ATP], None),
      # "add" names a ligand only where it begins the request
      ("Add ATP.", [ATP], "ATP"),
      ("Please add the ligand GDP.", [ATP], "GDP"),
      ("Fit the ligand and add TLS groups.", [ATP], None),
      ("Add TLS groups.", [ATP], None),
      # words that are no code; a fitting word is a word of its own
      ("Fit the model and fit all of it.", [ATP], None),
      ("Fit any ligand.", [ATP], None),
      ("Replace ATP.", [ATP], None),
      ("Re-fit ATP.", [ATP], "ATP"),
      # a file of the session before its code; a file that is not
      # known as a ligand file gives its code, but not in quotes
      ("Fit ATP.pdb.", [ATP], ATP),
      ("Fit ATP.pdb.", [], "ATP"),
      ("Fit GDP.pdb.", [ATP], "GDP"),
      ('Fit "GDP.pdb".', [ATP], None),
      ('Fit "ATP.pdb".', [ATP], ATP),
      ("Fit lig/ATP.pdb.", ["/w/lig/ATP.pdb", NAD], "/w/lig/ATP.pdb"),
      ("The ligand is GDP.cif.", [ATP, gdp], gdp),
      ("The ligand to be fit is gdp.CIF", [ATP, gdp], gdp),
      ("Fit PDB.pdb. Fit GDP.", ["/w/PDB.pdb"], "GDP"),
      ("Fit any/ATP.pdb.", ["/w/any/ATP.pdb", NAD], "/w/any/ATP.pdb"),
      # where the name of a file ends
      ("Fit ATP.pdb.-backup into the density.", [ATP], "ATP"),
      ("Fit ATP.pdb_old.", [ATP], "ATP"),
      ("Fit ATP.pdb.gz.", [ATP], "ATP"),
      # of files of one name the last listed; the name as written
      # before the name without regard to case
      ("Fit ATP.pdb.", ["/a/ATP.pdb", "/b/ATP.pdb"], "/b/ATP.pdb"),
      ("Fit /a/ATP.pdb.", ["/a/ATP.pdb", "/b/ATP.pdb"], "/a/ATP.pdb"),
      ("Fit ATP.pdb.", ["/w/ATP.pdb", "/w/atp.pdb"], "/w/ATP.pdb"),
      ("Fit atp.PDB.", ["/w/ATP.pdb"], "/w/ATP.pdb"),
      ("Fit ATP.sdf.", ["/w/ATP.sdf", NAD], "/w/ATP.sdf"),
      # a name that goes on after what is read as the name of a file
      ("Fit ATP.pdb.bak.", ["/w/ATP.pdb.bak", ATP], "/w/ATP.pdb.bak"),
      ('Fit "ATP.pdb.bak".', ["/w/ATP.pdb.bak", ATP], "/w/ATP.pdb.bak"),
      ("Fit ATP.pdb.bak.", [ATP], "ATP"),
      # the letter of a drive is part of the name
      ("Fit C:\\lig\\ATP.pdb.", ["C:\\lig\\ATP.pdb", "D:\\lig\\ATP.pdb"],
       "C:\\lig\\ATP.pdb"),
      ("Fit D:/lig/ATP.pdb.", ["C:\\lig\\ATP.pdb", "D:\\lig\\ATP.pdb"],
       "D:\\lig\\ATP.pdb")):
    r = ic.ligand_request(text, files)
    assert_equal(r.ligand, expected, repr(text))
    assert_true(r.decision != ic.DECLINED, repr(text))
  for text, decision in (
      ("Do not fit ADP. The ligand is ADP.", ic.DECLINED),
      # a refusal with a phrase between commas names nothing to fit
      ("Do not, under any circumstances, fit ATP.", ic.DECLINED),
      ("Do not fit ADP. The ligand is GDP.", ic.DECLINED),
      # three characters after "use" or "add" are no residue code
      # unless "ligand" says so
      ("Do not fit ADP, use NCS.", None),
      ("Do not fit ADP, use the NCS ligand.", ic.ASKED),
      ("Do not skip the old ligand.", None),
      # (one code in the place of another, and no word for a ligand:
      # no request)
      ("Do not fit GDP, fit XYZ.", None),
      ("Do not fit ATP.pdb. The ligand is in GDP.cif.", ic.DECLINED),
      # the same ligand declined and put in its own place: unclear
      ("Do not fit ADP, fit ADP.pdb.", None),
      ("Do not fit ATP.pdb, fit ATP.pdb.", None),
      ("Do not fit ATP.pdb, fit ATP.", None),
      ("Do not fit GDP.cif, fit ATP.", ic.ASKED)):
    assert_equal(ic.ligand_request(text, [ATP, gdp]).decision, decision,
                 repr(text))
  for text, files, ligand, declined, instead in (
      # (a refinement method that is declined is no ligand)
      ("Do not use NCS. Fit the NCS ligand.", [ATP, "/w/NCS.pdb"], "NCS",
       (), None),
      ("Do not use the NCS ligand. Fit the ligand.", [ATP, "/w/NCS.pdb"],
       None, ("NCS", "/w/NCS.pdb"), ATP),
      ("Do not fit ligand code: ADP. The ligand is ADP.",
       [ATP, "/w/ADP.pdb"], None, ("ADP", "/w/ADP.pdb"), None),
      # one code in the place of another, with no word for a ligand
      # (the same code or its file in its own place: unclear, and
      # nothing is declined)
      ("Do not fit GDP, fit GDP.cif.", [ATP, gdp], gdp, (), None),
      ("Do not fit GDP, fit GDP.", [ATP, gdp], "GDP", (), None),
      ("Do not fit GDP, fit XYZ.", [ATP, gdp], "XYZ", ("GDP", gdp), None),
      # a file in quotes on a drive; a longer name on a drive; the
      # spelling of a name that is no stand-in
      ('Fit the ligand. Do not fit "C:/lig/ATP.pdb".',
       ["C:/lig/ATP.pdb", "D:/lig/ATP.pdb"], None, ("C:/lig/ATP.pdb",),
       "D:/lig/ATP.pdb"),
      ("Fit C:/lig/GDP.pdb.bak.", ["C:/lig/GDP.pdb.bak"],
       "C:/lig/GDP.pdb.bak", (), None),
      ("Fit ATP.sdf.", ["/w/ATP.sdf", "/w/atp.sdf"], "/w/ATP.sdf", (), None),
      ("Fit atp.sdf.", ["/w/atp.sdf", "/w/ATP.sdf"], "/w/atp.sdf", (),
       None),
      ("Fit ATP.sdf. Compare atp.sdf.", ["/w/atp.sdf", "/w/ATP.sdf"],
       "/w/ATP.sdf", (), None),
      # (a name that the scanner knows is as it is written)
      ("Compare ATP.pdb. Fit atp.pdb.", [ATP, "/w/atp.pdb"], "/w/atp.pdb",
       (), None),
      # a file with a longer word for a ligand as its name
      ("Fit inhibitor.pdb.", ["/w/inhibitor.pdb", ATP], "/w/inhibitor.pdb",
       (), None),
      ("Fit the ligand cofactor.cif.", ["/w/cofactor.cif", ATP],
       "/w/cofactor.cif", (), None),
      ("Fit HEME.pdb.", ["/w/HEME.pdb", ATP], "/w/HEME.pdb", (), None),
      # (a word that is not the file's own names no file)
      ("Fit quickly ATP.pdb.", [ATP], None, (), None),
      ("Fit the ligand. Do not fit inhibitor.pdb.",
       ["/w/inhibitor.pdb", ATP], None, ("/w/inhibitor.pdb",), ATP),
      ("Do not fit ADP, fit inhibitor.pdb.", ["/w/inhibitor.pdb", ATP],
       "/w/inhibitor.pdb", ("ADP",), None),
      # a plain refusal after a comma declines what it names
      ("Fit the ligand, do not fit ligand_NAD.pdb. Do not fit ATP.pdb.",
       [ATP, NAD], None, (ATP, NAD), None),
      ("Fit ATP, do not fit NAD.", [ATP, NAD], "ATP", ("NAD", NAD), None),
      ("Fit ligand_NAD.pdb and do not fit ligand_NAD.pdb.", [ATP, NAD],
       None, (NAD,), ATP),
      ("Fit the ligand then do not fit NAD.", [ATP, NAD], None,
       ("NAD", NAD), ATP),
      ("Do not fit ligand code : ADP. Fit ATP. The ligand is ADP.",
       [ATP, "/w/ADP.pdb"], "ATP", ("ADP", "/w/ADP.pdb"), None),
      ("Ligand code  : ATP. Fit the ligand.", [NAD], "ATP", (), None),
      ("Ligand to be fit is: ATP. Fit the ligand.", [NAD], "ATP", (), None),
      # (the word before a file is the file's, far into a sentence
      # too: the code ATP is not declined, the other ATP file is left)
      ("Fit the ligand that I gave you with the other files of this "
       "session today, do not fit ATP.pdb.", [ATP, "/w/ATP_2.pdb"], None,
       (ATP,), "/w/ATP_2.pdb"),
      # how many after "add" is no residue code
      ("Add one ATP into the density.", [ATP, NAD], "ATP", (), None),
      ("Add TLS groups and fit the ligand.", [ATP, NAD], None, (), None),
      # ("add" names a ligand only where it begins the request)
      ("Fit the ligand and add GOL molecules.", [ATP, NAD], None, (), None),
      ("Add GOL into the density.", [ATP, NAD], "GOL", (), None),
      # a file that is declined in another spelling is not fitted
      # by the code in its name
      ("Fit ATP.pdb. Do not fit atp.pdb.", [NAD], None, (), None),
      ("Ligand = : ATP. Fit the ligand.", [NAD], "ATP", (), None),
      # blanks before the colon with which a ligand is named
      ("Ligand code : ATP. Fit the ligand.", [NAD], "ATP", (), None),
      ("Ligand\ncode: ATP. Fit the ligand.", [NAD], "ATP", (), None),
      # "heme" is a ligand and no residue code
      ("Do not skip heme.", [], None, (), None),
      ("Do not skip ATP.", [], "ATP", (), None)):
    r = ic.ligand_request(text, files, ATP)
    assert_equal((r.ligand, r.declined, r.instead),
                 (ligand, declined, instead), repr(text))
  # what is put in the place of a ligand: the other is declined
  r = ic.ligand_request("Do not fit NAD, fit ATP.", [ATP, NAD])
  assert_equal((r.ligand, r.declined), ("ATP", ("NAD", NAD)))
  # the last listed file that is not declined, with none preferred
  r = ic.ligand_request("Fit the ligand. Do not fit NAD.", [NAD, ATP, FAD])
  assert_equal(r.instead, FAD)
  # the decision does not go by the names of the files: a sentence
  # that would read in another way with them is read without them
  for text in ("Do not fit ATP, fit ATP.pdb.",
               "Do not fit ATP, fit ATP GDP.cif.",
               "Do not fit NAD, fit PDB.pdb.",
               "Do not fit a.pdb, fit a.pdb.",
               "Do not fit ADP. Fit PDB.pdb."):
    r = ic.ligand_request(text, [ATP, gdp])
    assert_equal(r.decision,
                 ic.ligand_request(without_file_names(text).lower()).decision,
                 repr(text))
    assert_equal(r.ligand, None, repr(text))
  print("  PASSED")


def test_what_was_read_is_plain_data():
  """What was read goes into the directives as plain data and comes
  back the same, with the files of the session it is used in.
  Data of another form gives None (the text is then read)."""
  print("Test: what_was_read_is_plain_data")
  files = [ATP, NAD, FAD]
  texts = [text for text, expected in WORDS_ALONE] + list(NOTHING_NAMED) + [
    pair["user"] for pair in PAIRS] + [
    "Fit the ligand. Do not fit NAD.", "Do not fit GDP.", "Refine.", ""]
  for text in texts:
    direct = ic.ligand_request(text, files, ATP)
    data = json.loads(json.dumps(ic.ligand_request(text).as_data()))
    again = ic.ligand_request_from_data(data, files, ATP)
    for name in ("decision", "file", "code", "ligand", "declined_codes",
                 "declined_names", "declined_files", "instead", "places"):
      assert_equal(getattr(again, name), getattr(direct, name),
                   "%r %s" % (text, name))
    assert_equal(again.as_data(), data, repr(text))
  for data in (None, "asked", [], {}, {"decision": "maybe"},
               {"decision": "asked", "places": [[1, None]]},
               {"decision": "asked", "places": ["ATP"]},
               {"decision": "asked", "places": ["AB"]},
               {"decision": "asked", "places": [["ATP", None, None]]},
               {"decision": None, "declined_codes": "NAD"},
               {"decision": None, "declined_names": [3]}):
    assert_equal(ic.ligand_request_from_data(data, files, ATP), None,
                 repr(data))
  # what is no text says nothing, and nothing raises
  for text in (None, 3, [], b"Fit ATP."):
    r = ic.ligand_request(text, files, ATP)
    assert_equal((r.decision, r.ligand, r.declined, r.instead),
                 (None, None, (), None), repr(text))
  r = ic.ligand_request("Fit ATP.pdb.", ["", None, 3, ATP], None)
  assert_equal(r.ligand, ATP)
  print("  PASSED")


def test_the_users_own_words():
  """The user's part of the raw advice: without the headings and
  without the text of a README file."""
  print("Test: the_users_own_words")
  for user, readme, expected in (
      ("Do not fit NAD.", None, "Do not fit NAD."),
      ("Do not fit NAD.", "Fit the ligand.", "Do not fit NAD."),
      ("  Fit ATP.\n\nThen refine.  ", "Read me.", "Fit ATP.\n\nThen refine."),
      (None, "Fit the ligand.", ""),
      ("", "Fit the ligand.", ""),
      (None, None, "")):
    assert_equal(users_own_words(combine_raw_advice(user, readme)), expected,
                 repr((user, readme)))
  # a text with no heading is the user's as a whole
  assert_equal(users_own_words(" Fit ATP. "), "Fit ATP.")
  assert_equal(users_own_words(None), "")
  assert_equal(users_own_words(3), "")
  print("  PASSED")


def test_the_users_words_are_read_and_carried():
  """For every live pair the directives carry the reading of the
  user's words, by the rules and with a language model: the decision,
  and phenix.ligandfit on the skip list exactly where the fit is
  declined.  What the language model made of the words does not
  decide."""
  print("Test: the_users_words_are_read_and_carried")
  for pair in PAIRS:
    for model in (False, True):
      d = _directives(pair, model)
      what = "%r model=%s" % (pair["user"], model)
      assert_equal(_request(d).get("decision"), pair["decision"], what)
      # the server's own reply may skip the fit; the rules do so only
      # for a refusal
      if pair["decision"] == "declined":
        assert_true(_skipped(d), what)
      elif not model:
        assert_true(not _skipped(d), what)
      # the field is plain data: it survives the session file
      assert_equal(json.loads(json.dumps(_request(d))), _request(d), what)
  print("  PASSED")


def test_the_final_command_has_the_ligand_that_is_asked_for():
  """For every live pair in which the fit is not declined, the
  command that BUILD makes from the rewritten text and the directives
  has the ligand that the user's words ask for: the residue code, or
  the session's file where the user named the file; and what the
  builder chooses by itself where the words name none.  With a second
  and a third ligand file in the session."""
  print("Test: the_final_command_has_the_ligand_that_is_asked_for")
  for pair in PAIRS:
    if pair["decision"] == "declined":
      continue
    for model in (False, True):
      d = _directives(pair, model)
      for files in (TWO, THREE):
        assert_equal(_ligand(pair["rewrite"], d, files=files),
                     _expected_ligand(pair, files),
                     "%r model=%s %d files" % (
                       pair["user"], model, len(files)))
  print("  PASSED")


def test_a_fit_declined_in_the_users_words_is_not_made():
  """For every live pair in which the user declines the fit:
  phenix.ligandfit is not offered and the plan has no ligand stage,
  whatever the rewritten text says.  Where the fit is asked for, the
  program is offered and the plan has the stage."""
  print("Test: a_fit_declined_in_the_users_words_is_not_made")
  rebuilds = []
  for pair in PAIRS:
    d = _directives(pair)
    offered = FIT in _offered(pair["rewrite"], d)
    stage = "ligand_fitting" in _stages(pair["rewrite"], d)
    if pair["decision"] == "declined":
      assert_true(not offered, pair["user"])
      assert_true(not stage, pair["user"])
    elif pair["decision"] == "asked":
      assert_true(offered, pair["user"])
      # (the plan with a rebuild stage has no ligand stage: where
      # the rewritten text has a rebuild word, "Experiment Type:
      # X-ray refinement / model building", the fit is offered and
      # is in no stage, as it was)
      rebuilt = "model_rebuilding" in _stages(pair["rewrite"], d)
      assert_true(stage or rebuilt, pair["user"])
      rebuilds.append(rebuilt)
  assert_equal(sum(rebuilds), 1, rebuilds)
  print("  PASSED")


# The words alone, as an older client or a run without a language
# model gives them: the text is the user's, and there is no other.
# (An outside review, 2026-12-26, and the review of a version that
# was not used: each of these gave the other ligand file.)
WORDS_ALONE = (
  ("Do not fit NAD. Add ATP.", "ATP"),
  ('Do not fit NAD, fit "ATP.pdb".', ATP),
  ('Do not fit NAD, add "ATP.pdb".', ATP),
  ('Do not fit NAD, use "ATP.pdb".', ATP),
  ("Do not fit NAD, fit ATP.", "ATP"),
  ("Do not skip the ATP ligand.", "ATP"),
  ("Do nothing except fit ATP.", "ATP"),
  ("Do not avoid fitting ATP.", "ATP"),
  # (these gave what they give)
  ("Do not just fit ATP. Validate as well.", "ATP"),
  ("Do not just fit ATP. Do not fit NAD. Refine too.", "ATP"),
  ("Do not only fit ATP. Validate as well.", "ATP"),
  ("Do not fit ligand code ADP. Fit ATP.", "ATP"),
  ("Do not fit ADP. Fit ATP.", "ATP"),
  ("Do not fit ADP. Fit ATP.pdb.", ATP),
  ('Fit "ATP.pdb" into the density.', ATP),
  ("Fit /w/ATP.pdb into the density.", ATP),
)
# ... a refusal under a condition: nothing is asked for and nothing is
# declined, also where a line is wrapped
UNDER_A_CONDITION = (
  "If the density is poor,\ndo not fit NAD.",
  "If the density is poor, do not fit NAD.",
)
# ... and words that put the fit off: nothing is asked for and nothing
# is declined, also where a line is wrapped, and the builder chooses
# as for no advice
NOTHING_NAMED = (
  "Do not fit NAD\nuntil the model is refined.",
  "Do not fit NAD until the model is refined.",
  "Do not fit NAD, add NAD after refinement.",
  "Do not fit NAD, fit NAD.",
)


def test_the_words_alone_give_the_same():
  """Without a rewritten text (the advice is the user's own): the
  directives carry the same reading, and the command has the ligand,
  with two and with three ligand files.  The same from the text
  alone, where the directives carry nothing (an older session)."""
  print("Test: the_words_alone_give_the_same")
  for text, expected in WORDS_ALONE:
    d = de.extract_directives_simple(text, raw_advice=text)
    assert_equal(_request(d).get("decision"), "asked", repr(text))
    assert_true(not _skipped(d), repr(text))
    for files in (TWO, THREE):
      for directives in (d, {}):
        assert_equal(_ligand(text, directives, files=files), expected,
                     "%r %d files, directives %s" % (
                       text, len(files), bool(directives)))
  for text in NOTHING_NAMED:
    d = de.extract_directives_simple(text, raw_advice=text)
    assert_equal(_request(d, None).get("decision"), None, repr(text))
    assert_true(not _skipped(d), repr(text))
    for files in (TWO, THREE):
      for directives in (d, {}):
        assert_equal(_ligand(text, directives, files=files),
                     _builders_choice(files=files), repr(text))
  print("  PASSED")


def test_a_declined_file_is_not_the_builders_choice():
  """Where the fit is still to be made and the words decline one
  ligand of the session, the command does not get that ligand's file
  although the builder would choose it by itself (its name has
  "ligand" in it): the ligand is taken from the other known ligand
  files, the client's best ligand file first.  A file is declined by
  its path, or by its residue code as a word of its name; a file of
  the same name in another folder is not."""
  print("Test: a_declined_file_is_not_the_builders_choice")
  assert_equal(_builders_choice(files=TWO), NAD)
  for text in ("Fit the ligand. Do not fit NAD.",
               "Fit the ligand. Do not fit ligand_NAD.pdb.",
               'Fit the ligand. Do not fit "/w/ligand_NAD.pdb".'):
    d = de.extract_directives_simple(text, raw_advice=text)
    for directives in (d, {}):
      assert_equal(_ligand(text, directives, files=TWO), ATP, repr(text))
  # with three, the declined one is not taken and nothing else changes
  d = de.extract_directives_simple(
    "Fit the ligand. Do not fit NAD.",
    raw_advice="Fit the ligand. Do not fit NAD.")
  got = _ligand("Fit the ligand. Do not fit NAD.", d, files=THREE)
  assert_true(got in (ATP, FAD), got)
  # the code as a word of the name: NADH.pdb is not NAD
  nadh = "/w/ligand_NADH.pdb"
  files = BASE + [ATP, nadh]
  d = de.extract_directives_simple(
    "Fit the ligand. Do not fit NAD.",
    raw_advice="Fit the ligand. Do not fit NAD.")
  assert_equal(_ligand("Fit the ligand. Do not fit NAD.", d, files=files),
               _builders_choice(files=files))
  # by its path: the file of that name in another folder stays
  other = "/old/ligand_NAD.pdb"
  text = "Fit the ligand. Do not fit /old/ligand_NAD.pdb."
  d = de.extract_directives_simple(text, raw_advice=text)
  assert_equal(_ligand(text, d, files=BASE + [other, NAD], best=None), NAD)
  # nothing is taken out of what the session holds
  before = copy.deepcopy(d)
  _ligand(text, d, files=TWO)
  assert_equal(d, before)
  print("  PASSED")


def test_a_readme_is_read_as_before():
  """Where the user wrote no advice and the text is that of a README
  file, the user's words are none: nothing is carried, and the
  reading is that of the text given, as it was."""
  print("Test: a_readme_is_read_as_before")
  readme = ("This tutorial refines a model.  Do not fit the ligand in "
            "this exercise.")
  rewrite = "3. **Primary Goal**: Fit the ATP ligand and refine."
  raw = combine_raw_advice(None, readme)
  d = de.extract_directives_simple(rewrite, raw_advice=raw)
  assert_equal(_request(d, None), {})
  assert_equal(d, de.extract_directives_simple(rewrite))
  assert_equal(
    ic.ligand_request_of(d, rewrite).decision,
    ic.ligand_fit_in_advice(without_file_names(rewrite).lower()))
  assert_equal(ic.ligand_fit_instruction(rewrite, d), "asked")
  # ... and the user's words decide where there are both
  raw = combine_raw_advice("Do not fit the ligand.", readme)
  d = de.extract_directives_simple(rewrite, raw_advice=raw)
  assert_equal(_request(d).get("decision"), "declined")
  assert_true(_skipped(d))
  print("  PASSED")


def test_the_reading_of_the_words_is_kept_when_directives_are_merged():
  """The server merges the directives made with a language model
  (from the user's words) with those made by the rules from the
  rewritten text alone: the reading of the user's words stays."""
  print("Test: the_reading_of_the_words_is_kept_when_directives_are_merged")
  pair = [p for p in PAIRS if p["user"].startswith('Do not fit "ATP.pdb"')][0]
  from_words = _directives(pair, model=True)
  from_rewrite = de.extract_directives_simple(pair["rewrite"])
  assert_equal(_request(from_words).get("decision"), "declined")
  for merged in (de.merge_directives(from_words, from_rewrite),
                 de.merge_directives(from_rewrite, from_words)):
    assert_equal(_request(merged).get("decision"), "declined")
  print("  PASSED")


# For the agreement of the decision and the ligand: wordings, each
# with every name
_WORDINGS = (
  "Fit %s.", "Fit the %s ligand.", "Please fit %s into the density.",
  "Do not fit %s.", "Don't fit %s.", "Never fit %s", "Skip the %s ligand.",
  "Do not fit %s yet.", "Do not fit %s until the model is refined.",
  "If the density is poor, do not fit %s.", "Do not just fit %s.",
  "Do not skip the %s ligand.", "Do not avoid fitting %s.",
  "Do nothing except fit %s.", "Refine without %s.", "Add %s.",
  "- Fit %s", "The ligand is %s.", "Do not fit %s, fit ATP.",
  "Do not fit %s, add ATP after refinement.", "Do not fit %s?",
)
_NAMES = ("NAD", "ATP", "ADP", "GDP", "ligand_NAD.pdb", '"ligand_NAD.pdb"',
          "/w/ligand_NAD.pdb", "the ligand", "any ligands")
_JOINS = (" ", "\n", "\n\n", " Then refine. ")


def _texts():
  for first in _WORDINGS:
    for name in _NAMES:
      yield first % name
      for second in ("Fit ATP.", "Do not fit ATP.", "Fit ATP.pdb.",
                     "Refine the model."):
        for join in _JOINS:
          yield (first % name) + join + second
          yield second + join + (first % name)


def test_the_decision_and_the_ligand_cannot_disagree():
  """Over some thousands of texts: ligand_fit_in_advice is the
  decision of the one reading; a fit that is declined has no ligand;
  the ligand is never one that is declined; the reading is the same
  for the text with the names of its files and with their stand-ins;
  and no command gets a ligand file that the words decline
  (declined_files: the files of ligand_files that are declined)."""
  print("Test: the_decision_and_the_ligand_cannot_disagree")
  count = all_declined = 0
  for text in _texts():
    count += 1
    r = ic.ligand_request(text, ligand_files=[ATP, NAD])
    assert_equal(ic.ligand_fit_in_advice(text), r.decision, repr(text))
    assert_true(r.decision in (ic.ASKED, ic.DECLINED, None), repr(text))
    if r.decision == ic.DECLINED:
      assert_equal(r.ligand, None, repr(text))
    if r.ligand is not None:
      assert_true(r.ligand not in r.declined, repr(text))
    stood_in = without_file_names(text).lower()
    assert_equal(ic.ligand_request(stood_in).decision, r.decision,
                 repr(text))
    if r.decision != ic.DECLINED and count % 7 == 0:
      d = de.extract_directives_simple(text, raw_advice=text)
      got = _ligand(text, d, files=TWO)
      # (where every ligand file is declined and the fit is still
      # made, none is left to take: the builder chooses)
      if set(r.declined_files) != set([ATP, NAD]):
        assert_true(got not in r.declined_files, "%r %r" % (text, got))
      else:
        all_declined += 1
  assert_true(0 < all_declined < 20, all_declined)
  assert_true(count > 3000, count)
  print("  PASSED (%d texts)" % count)


def _command(text, directives, files, named=None, best=None,
             strategy=None):
  """The command that BUILD makes for phenix.ligandfit."""
  session_info = {"experiment_type": "xray"}
  if best:
    session_info["best_files"] = dict(best)
  state = dict(
    session_info=session_info, available_files=list(files),
    workflow_state=dict(
      state="xray_refined", experiment_type="xray",
      valid_programs=[FIT, "STOP"],
      categorized_files=_categorize_files(list(files), files_local=False)),
    history=[], directives=copy.deepcopy(directives), cycle_number=4,
    files_local=False, attempt_number=0, user_advice=text,
    previous_attempts=[], bad_inject_params={},
    intent=dict(program=FIT, files=dict(named or {}),
                strategy=dict(strategy or {})))
  return graph_nodes.build(state).get("command") or ""


def test_what_is_carried_and_when():
  """Nothing is carried where the user's own words are not known
  (no raw advice), or where neither they nor the text given say
  anything of a ligand: the directives are then as they were.  The
  reading of the words is carried where only the text given says
  something; a field that a language model wrote is replaced or
  taken out; the validator keeps what is of the form and takes out
  what is not; the display has one line."""
  print("Test: what_is_carried_and_when")
  for text in ("Refine the model.", "Run xtriage and stop.",
               "Solve the structure by MR with resolution 2.5."):
    d = de.extract_directives_simple(text, raw_advice=text)
    assert_true(FIELD not in (d.get("workflow_preferences") or {}), d)
  assert_equal(de.extract_directives_simple("Good luck with this one."), {})
  # the words say nothing, the text given does
  d = de.extract_directives_simple(
    "Primary Goal: Refine the model. Do not fit the ligand.",
    raw_advice=combine_raw_advice("Refine the model.", None))
  assert_equal(_request(d), {
    "decision": None, "places": [], "declined_codes": [],
    "declined_names": []})
  assert_true(not _skipped(d), d)
  # ... also through extract_directives where it has no raw advice
  # and goes by the rules (a review, 2026-12-27)
  text = "Primary Goal: Fit ATP into the density."
  d = de.extract_directives(text, use_rules_only=True)
  assert_equal(_request(d, None), {})
  assert_equal(d, de.extract_directives_simple(text))
  d = de.extract_directives(text, use_rules_only=True, raw_advice="Fit ATP.")
  assert_equal(_request(d).get("decision"), "asked")
  # without the user's own words: as it was
  for text in ("Fit ATP.", "Do not fit the ligand.",
               "Fit the ligand. Do not fit NAD."):
    d = de.extract_directives_simple(text)
    assert_equal(_request(d, None), {}, text)
    with_words = de.extract_directives_simple(text, raw_advice=text)
    assert_equal(_request(with_words),
                 ic.ligand_request(text).as_data(), text)
    with_words["workflow_preferences"].pop(FIELD)
    if not with_words["workflow_preferences"]:
      del with_words["workflow_preferences"]
    assert_equal(with_words, d, text)
  # a field from a language model: replaced, or taken out
  real = de._call_llm
  try:
    for text, model_wrote, expected in (
        ("Fit ATP into the density.", {"decision": "declined"}, "asked"),
        ("Fit ATP into the density.", "declined", "asked"),
        ("Refine the model again.", {"decision": "declined"}, None)):
      de._call_llm = lambda *a, **k: json.dumps(
        {"workflow_preferences": {FIELD: model_wrote}})
      d = de.extract_directives(
        text, provider="openai", raw_advice=combine_raw_advice(text, None))
      assert_equal(_request(d, None).get("decision"), expected, text)
      assert_true(not _skipped(d), d)
      if expected is None:
        assert_true(FIELD not in (d.get("workflow_preferences") or {}), d)
  finally:
    de._call_llm = real
  # the validator
  good = ic.ligand_request("Fit ATP. Do not fit NAD.").as_data()
  kept = de.validate_directives({"workflow_preferences": {FIELD: good}})
  assert_equal(kept, {"workflow_preferences": {FIELD: good}})
  for bad in ("asked", {"decision": "maybe"}, ["ATP"], None):
    assert_equal(
      de.validate_directives({"workflow_preferences": {FIELD: bad}}), {})
  # the display
  shown = de.format_directives_for_display(
    {"workflow_preferences": {FIELD: good}})
  assert_true(
    "ligand_request: asked for; ligand named: ATP; not to be fitted: NAD "
    "(the user's own words)" in shown, shown)
  print("  PASSED")


def test_directives_without_the_reading_do_not_take_it_out():
  """merge_directives: directives that carry no reading (those made
  from a text alone) leave the reading of the user's words as it
  is, whichever side they are on; nothing is changed in place."""
  print("Test: directives_without_the_reading_do_not_take_it_out")
  words = {"workflow_preferences": {
    FIELD: ic.ligand_request("Do not fit the ligand.").as_data(),
    "skip_programs": [FIT]}}
  other = {"workflow_preferences": {"skip_programs": ["phenix.autobuild"]},
           "stop_conditions": {"after_program": "phenix.refine"}}
  for base, over in ((words, other), (other, words)):
    before = copy.deepcopy((base, over))
    merged = de.merge_directives(base, over)
    assert_equal(_request(merged).get("decision"), "declined")
    assert_true(_skipped(merged))
    assert_equal((base, over), before)
  print("  PASSED")


def test_a_declined_file_that_was_chosen_is_not_fitted():
  """Where the files of the command already name a ligand file that
  the user's words decline (a language model chose it), and another
  is left, that one is fitted.  A file that is not declined stays;
  so does a declined one where none is left.  The file to fit in
  the place of a declined one is never one that holds restraints
  only (ligand_cif)."""
  print("Test: a_declined_file_that_was_chosen_is_not_fitted")
  def ligands(command):
    return [w[len("ligand="):] for w in command.split()
            if w.startswith("ligand=")]
  text = "Fit the ligand. Do not fit NAD."
  d = de.extract_directives_simple(text, raw_advice=text)
  for directives in (d, {}):
    assert_equal(ligands(_command(
      text, directives, TWO, {"ligand": NAD}, BEST)), [ATP])
    assert_equal(ligands(_command(
      text, directives, TWO, {"ligand": ATP}, BEST)), [ATP])
    # none is left: as it was chosen
    assert_equal(ligands(_command(
      text, directives, BASE + [NAD], {"ligand": NAD})), [NAD])
  # a residue code from the language model (the strategy) that the
  # words decline is not taken (a review, 2026-12-27)
  words = "Do not fit NAD. Fit ATP.pdb."
  carried = de.extract_directives_simple(
    "Fit NAD into the density.", raw_advice=words)
  assert_equal(_request(carried).get("declined_codes"), ["NAD"])
  for strategy, expected in (({"ligand": "NAD"}, [ATP]),
                             ({"ligand": "GDP"}, ["GDP"])):
    assert_equal(ligands(_command(
      "Fit NAD into the density.", carried, TWO, best=BEST,
      strategy=strategy)), expected)
  # a declined file that was chosen gives way also to a residue code
  # that the words name, and where it was chosen as a list (a second
  # review, 2026-12-27)
  assert_equal(ligands(_command(
    "Do not fit NAD. Fit ATP.", {}, TWO, named={"ligand": NAD}, best=BEST)),
    ["ATP"])
  assert_equal(ligands(_command(
    "Do not fit NAD. Fit ATP.pdb.", {}, TWO, named={"ligand": [NAD]},
    best=BEST)), [ATP])
  # a declined restraints file is not the builder's choice while a
  # ligand file is left (a third review, 2026-12-27)
  GDP, NADCIF = "/w/GDP.pdb", "/w/NAD.cif"
  assert_equal(ligands(_command(
    "Fit GDP.pdb. Do not fit NAD.cif.", {}, BASE + [GDP, NADCIF],
    best={"ligand_pdb": GDP, "ligand_cif": NADCIF})), [GDP])
  # ... and the file that the words name is fitted where the client
  # prefers another ligand file, in either order, with the reading
  # carried (a new session: the fit is not on the skip list) and
  # without it (an outside review, 2026-12-28)
  # (a name that is known as that of a ligand file: GDP.pdb alone,
  # with nothing to read, is not)
  LGDP = "/w/ligand_GDP.pdb"
  for said in ("Fit ligand_GDP.pdb. Do not fit NAD.cif.",
               "Do not fit ADP. Fit ligand_GDP.pdb.",
               "Fit ligand_GDP.pdb."):
    read = de.extract_directives_simple(said, raw_advice=said)
    assert_true(not _skipped(read), repr(said))
    for directives in (read, {}):
      assert_equal(ligands(_command(
        said, directives, BASE + [ATP, LGDP, NADCIF],
        best={"ligand_pdb": ATP, "ligand_cif": NADCIF})), [LGDP], repr(said))
  # where the fit as a whole is declined and this step is reached
  # all the same (an older session), a declined file is not chosen
  # while another is left
  assert_equal(ligands(_command("Do not fit NAD.", {}, TWO, best=BEST)),
               [ATP])
  # restraints are not taken in the place of a declined ligand:
  # with a ligand file left that one, with none the builder chooses
  cif = "/w/ATP_restraints.cif"
  files = BASE + [ATP, NAD, cif]
  assert_equal(ligands(_command(text, d, files, best=BEST)), [ATP])
  assert_equal(ligands(_command(text, d, files)),
               ligands(_command("Refine the model.", {}, files)))
  print("  PASSED")


def test_the_last_resort_reads_the_same():
  """Where the builder gives no ligand (the session has no ligand
  file): the residue code that the words ask for is added to the
  command, and a code that is declined is not ("Do not fit ADP."
  gave ligand=ADP until 2026-12-27)."""
  print("Test: the_last_resort_reads_the_same")
  for text, expected in (
      ("Fit ATP into the density.", "ligand=ATP"),
      ("The ligand is NAD.", "ligand=NAD"),
      ("Do not fit ADP. Fit ATP.", "ligand=ATP")):
    for directives in (
        de.extract_directives_simple(text, raw_advice=text),
        de.extract_directives_simple(text), {}):
      command = _command(text, directives, BASE)
      assert_true(expected in command.split(), "%r %r" % (text, command))
  for text in ("Do not fit ADP.", "Do not dock the ligand ADP.",
               "Refine the model."):
    for directives in (
        de.extract_directives_simple(text, raw_advice=text),
        de.extract_directives_simple(text), {}):
      command = _command(text, directives, BASE)
      assert_true("ligand=" not in command, "%r %r" % (text, command))
  print("  PASSED")


def test_a_reading_that_fails_is_logged():
  """Where the parse itself fails, nothing is read (it never
  raises), and the failure is logged, not passed over."""
  import logging
  seen = []

  class Keep(logging.Handler):
    def emit(self, record):
      seen.append(record)

  def broken(advice):
    raise ValueError("stand-in for a fault in the parse")

  logger = logging.getLogger(ic.__name__)
  handler = Keep()
  held = ic._read_sentences
  logger.addHandler(handler)
  ic._read_sentences = broken
  try:
    r = ic.ligand_request("Do not fit ATP.", ligand_files=[ATP, NAD])
  finally:
    ic._read_sentences = held
    logger.removeHandler(handler)
  assert_equal(r.decision, None)
  assert_equal(r.ligand, None)
  assert_equal(len(seen), 1)
  assert_true(seen[0].levelno >= logging.ERROR)
  assert_true(seen[0].exc_info is not None)
  # and nothing is logged for a text that is read
  logger.addHandler(handler)
  try:
    ic.ligand_request("Do not fit ATP.", ligand_files=[ATP, NAD])
  finally:
    logger.removeHandler(handler)
  assert_equal(len(seen), 1)
  print("  PASSED")


def run_all_tests():
  run_tests_with_fail_fast()


if __name__ == "__main__":
  run_all_tests()
