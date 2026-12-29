"""
The name of a file is not a request.

Fault: a word in the name of a file was read like the user's own.
"refine PHASER.1.pdb" (the name that Phaser gives its model) was
planned as molecular replacement and got no stop after the
refinement; "validate phaser_001.pdb" and "refine phaser_output.pdb"
stopped after Phaser; "fit the ligand into autobuild_1.pdb with
lig.cif" stopped after AutoBuild.  The same texts with a file named
sample.pdb were a refinement, a validation and a ligand fit.

Now (raw_advice_scanner.without_file_names): the readers that look
in the advice for what the user asks for (a program, a method, a
stop, a rebuild, MR) read the text with each name of a file (folders
included) replaced by a stand-in.  The extension stays.  What stands
beside the name is read as before.  A name may still tell what the
file is: the words that say the model is placed (refine_001.pdb) are
looked for in the text as it is, as before.

Every reading here is made without a language model, or with a
stand-in for its reply.
"""

import contextlib
import io
import json
import os
import sys
import time
import traceback

_PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if _PROJECT_ROOT not in sys.path:
    sys.path.insert(0, _PROJECT_ROOT)

try:
    from tests.tst_utils import the_real_classifier
except ImportError:
    from libtbx.langchain.tests.tst_utils import the_real_classifier

with the_real_classifier():
    try:
        from libtbx.langchain.agent import (
            directive_extractor, intent_classifier, plan_generator,
            raw_advice_scanner, workflow_state)
    except ImportError:
        from agent import (
            directive_extractor, intent_classifier, plan_generator,
            raw_advice_scanner, workflow_state)

_FILES = ["model.pdb", "data.mtz", "seq.fa"]
_XTRIAGE = {"program": "phenix.xtriage",
            "command": "phenix.xtriage data.mtz",
            "result": "SUCCESS: done", "analysis": {"resolution": 2.0}}

# Names of files that hold a word which the readers take for a
# request where it stands in the text (%s is the extension)
_NAMES = (
    "PHASER.1.%s", "phaser_output.%s", "phaser_001.%s", "MR.1.%s",
    "mr_sad_model.%s", "autosol_1.%s", "AutoSol_run_1_/overall.%s",
    "autobuild_1.%s", "AutoBuild_run_1_/overall_best.%s",
    "rebuild-me.%s", "xtriage.%s", "polder_omit.%s", "ligandfit_1.%s",
    "dock_in_map_out.%s", "predict_and_build_0.%s", "anomalous.%s",
    "solve.%s", "stop_after_refine.%s", "skip_validation.%s",
    "density_modify.%s", "twinned.%s", "molprobity.%s",
    "refine_001.%s", "/data/phaser/molecular_replacement.%s",
    "~/runs/autobuild/x.%s", ".\\phaser\\out.%s", "sad.%s",
    "just_run_xtriage.%s", "do_not_refine.%s", "cryo-em.%s",
)
# ... and those of them that also tell that the data are anomalous
_TELL_ANOMALOUS = ("mr_sad_model.%s", "anomalous.%s", "sad.%s")
# What may stand right before and right after a name
_AROUND = (("", ""), ('"', '"'), ("'", "'"), ("(", ")"), ("", "."),
           ("", ","), ("model=", ""), (u"\u201c", u"\u201d"))


def _quiet(function, *args, **kwargs):
    with contextlib.redirect_stdout(io.StringIO()):
        return function(*args, **kwargs)


def _stop(text):
    """The stop that the directive reader records: (the program it
    stops after, the program it starts with)."""
    conditions = _quiet(directive_extractor.extract_directives_simple,
                        text).get("stop_conditions") or {}
    return (conditions.get("after_program"),
            conditions.get("start_with_program"))


def _reading(text):
    """What each reader of the advice makes of a text: the directives
    read without a language model, the plan context (with those
    directives and with none) and the plan, and what the workflow
    engine offers after xtriage (with those directives, and with
    none, where only the engine's own reading of the advice
    decides)."""
    directives = _quiet(directive_extractor.extract_directives_simple,
                        text)
    context = _quiet(plan_generator._build_context, user_advice=text,
                     available_files=_FILES, directives=directives)
    bare = _quiet(plan_generator._build_context, user_advice=text,
                  available_files=_FILES, directives=None)
    plan = _quiet(plan_generator.generate_plan, user_advice=text,
                  available_files=_FILES, directives=directives,
                  cycle_number=0)
    offered = []
    for given in (directives, {}):
        state = _quiet(
            workflow_state.detect_workflow_state, [dict(_XTRIAGE)],
            _FILES, directives=given,
            session_info={"user_advice": text}, files_local=False)
        offered.append((state.get("state"),
                        sorted(state.get("valid_programs") or [])))
    return {
        "directives": json.dumps(directives, sort_keys=True,
                                 default=str),
        "context": json.dumps(context, sort_keys=True, default=str),
        "context, no directives": json.dumps(bare, sort_keys=True,
                                             default=str),
        "plan": (plan.template_id if plan else None,
                 [s.id for s in plan.stages] if plan else None),
        "engine": offered[0],
        "engine, no directives": offered[1],
    }


def _same_reading(text, control, anomalous=False):
    """The text is read as the control.  anomalous: a name in the
    text tells that the data are anomalous (sad.mtz); the plan
    context then says so, as before, and nothing else differs."""
    got, want = _reading(text), _reading(control)
    if anomalous:
        for key in ("context", "context, no directives"):
            context = json.loads(want[key])
            assert context["has_anomalous_atoms"] is False, control
            context["has_anomalous_atoms"] = True
            want[key] = json.dumps(context, sort_keys=True, default=str)
    for key in sorted(want):
        assert got[key] == want[key], (
            text, control, key, got[key], want[key])


def _with_model(text, reply, raw_advice=None, prompts=None):
    """The directives of the language-model path, with a stand-in
    for the model that returns the given reply.  The prompt that the
    model gets is added to the list prompts, if one is given."""
    real = directive_extractor._call_llm

    def stand_in(prompt, provider, model, log):
        if prompts is not None:
            prompts.append(prompt)
        return json.dumps(reply)
    directive_extractor._call_llm = stand_in
    try:
        return _quiet(directive_extractor.extract_directives,
                      text, provider="openai",
                      log_func=lambda x: None, raw_advice=raw_advice)
    finally:
        directive_extractor._call_llm = real


def test_refine_the_model_of_phaser_is_a_refinement():
    """The fault itself, through each reader: "refine PHASER.1.pdb"
    is the refinement of a placed model with a stop after it, and no
    molecular replacement is planned or offered."""
    text = "refine PHASER.1.pdb"
    assert _stop(text) == ("phenix.refine", None), _stop(text)
    directives = _quiet(
        directive_extractor.extract_directives_simple, text)
    assert directives.get("stop_conditions") == {
        "after_program": "phenix.refine", "skip_validation": True,
        "stop_after_requested": True}, directives
    context = _quiet(plan_generator._build_context, user_advice=text,
                     available_files=_FILES, directives=directives)
    assert context["model_is_placed"] is True, context
    plan = _quiet(plan_generator.generate_plan, user_advice=text,
                  available_files=_FILES, directives=directives,
                  cycle_number=0)
    assert plan.template_id == "refine_placed", plan.template_id
    stages = [s.id for s in plan.stages]
    assert "molecular_replacement" not in stages, stages
    for given in (directives, {}):
        state = _quiet(
            workflow_state.detect_workflow_state, [dict(_XTRIAGE)],
            _FILES, directives=given,
            session_info={"user_advice": text}, files_local=False)
        assert state["state"] == "xray_refined", (given, state)
        offered = state["valid_programs"]
        assert "phenix.refine" in offered, (given, offered)
        assert "phenix.phaser" not in offered, (given, offered)
        assert "phenix.model_vs_data" not in offered, (given, offered)
    # the other reported texts
    for text, after in (
            ("validate phaser_001.pdb", "phenix.molprobity"),
            ("refine phaser_output.pdb", "phenix.refine"),
            ("fit the ligand into autobuild_1.pdb with lig.cif",
             "phenix.ligandfit"),
            ("phenix.polder PHASER.1.pdb data.mtz", "phenix.polder")):
        assert _stop(text) == (after, None), (text, _stop(text))


def test_a_file_name_reads_as_any_other_name():
    """Whatever words the name of a file holds, a request reads
    exactly as the same request with a file named sample: in the
    directives, the plan context, the plan and what the engine
    offers.  One thing a name still tells: that the data are
    anomalous (test_a_name_still_tells_what_the_file_is)."""
    count = 0
    for name in _NAMES:
        for i, (before, after) in enumerate(_AROUND):
            ext = ("pdb", "mtz", "cif")[(count + i) % 3]
            _same_reading(
                "refine %s%s%s" % (before, name % ext, after),
                "refine %ssample.%s%s" % (before, ext, after),
                anomalous=name in _TELL_ANOMALOUS)
            count += 1
    assert count == len(_NAMES) * len(_AROUND), count
    # other requests, other extensions, more than one name
    for text, control in (
            ("refine PHASER.1.pdb against PHASER.1.mtz",
             "refine sample.pdb against sample.mtz"),
            ("run xtriage on autosol_data.mtz",
             "run xtriage on sample.mtz"),
            ("run mtriage on phaser_map.mrc and stop",
             "run mtriage on sample.mrc and stop"),
            ("fit the ligand into autobuild_1.pdb with lig.cif",
             "fit the ligand into sample.pdb with sample.cif"),
            ("validate phaser_001.pdb with molprobity",
             "validate sample.pdb with molprobity"),
            ("don't run autobuild; refine PHASER.1.pdb",
             "don't run autobuild; refine sample.pdb"),
            ("refine AUTOBUILD.PDB", "refine sample.PDB"),
            ("solve the structure with p9.sca, phaser_seq.dat",
             "solve the structure with sample.sca, sample.dat"),
            ("phenix.refine PHASER.1.pdb data.mtz nproc=4",
             "phenix.refine sample.pdb sample.mtz nproc=4")):
        _same_reading(text, control)


def test_what_stands_beside_the_name_is_still_read():
    """A request beside the name of a file is read as before: "run
    phaser with PHASER.1.pdb" asks for Phaser, exactly as "run
    phaser with sample.pdb"."""
    for text, control, after in (
            ("run phaser with PHASER.1.pdb", "run phaser with sample.pdb",
             "phenix.phaser"),
            ("run MR with refine_001.pdb", "run MR with sample.pdb",
             "phenix.phaser"),
            ("run autobuild on phaser_1.pdb and phaser_1.mtz",
             "run autobuild on sample.pdb and sample.mtz",
             "phenix.autobuild"),
            ("use refine_001.pdb for molecular replacement",
             "use sample.pdb for molecular replacement",
             "phenix.phaser"),
            ("PHASER.1.pdb: run xtriage", "sample.pdb: run xtriage",
             "phenix.xtriage"),
            ("run phenix.map_sharpening on autosol.mrc",
             "run phenix.map_sharpening on sample.mrc",
             "phenix.map_sharpening")):
        _same_reading(text, control)
        assert _stop(text) == (after, None), (text, _stop(text))
    # the texts of the earlier fix for MR in a file name, as before
    for text, after in (("refine MR.pdb", "phenix.refine"),
                        ("refine with map.mrc", "phenix.refine"),
                        ("run MR.", "phenix.phaser"),
                        ("run MR with model.pdb", "phenix.phaser")):
        assert _stop(text) == (after, None), (text, _stop(text))


def test_a_name_still_tells_the_kind_of_experiment():
    """The words that say cryo-EM are looked for in the names of
    the map files too: a map named cryoem_map.ccp4 or
    half_map_cryo.ccp4 says
    cryo-EM, and a refinement asked for with it is a real-space
    one, as it was before the names of files were taken out."""
    for text in (
            "Refine the model into cryoem_map.ccp4 and stop",
            "Refine model.pdb against the half_map_cryo.ccp4 and stop",
            "Refine the model into map.mrc and stop"):
        assert _stop(text) == ("phenix.real_space_refine", None), (
            text, _stop(text))
    # ... and a density modification is that of a cryo-EM map
    text = "denmod data.mtz half_map.ccp4"
    assert _stop(text)[0] == "phenix.resolve_cryo_em", (
        text, _stop(text))
    # the same where a language model is asked, whatever it replies:
    # the rules that are read after its reply see the names of the
    # maps too
    for text in (
            "Refine the model into cryoem_map.ccp4 and stop",
            "Refine model.pdb against the half_map_cryo.ccp4 and stop"):
        for reply in (
                {"stop_conditions": {
                    "after_program": "phenix.real_space_refine",
                    "stop_after_requested": True}},
                {"stop_conditions": {"stop_after_requested": True}},
                {}):
            for raw in (None, text):
                got = (_with_model(text, reply, raw_advice=raw).get(
                    "stop_conditions") or {}).get("after_program")
                assert got == "phenix.real_space_refine", (
                    text, reply, raw, got)
    # without such a word it is an X-ray refinement, as before
    for text in ("Refine the model into sample.ccp4 and stop",
                 "Refine PHASER.1.pdb and stop"):
        assert _stop(text) == ("phenix.refine", None), (
            text, _stop(text))
    # only the name of a map says it: not the name of a model, and
    # not a folder
    for text in ("Refine half_map_model.pdb and stop",
                 "Refine sharpened_model.pdb and stop",
                 "Refine model.map_backup.pdb and stop",
                 "Refine cryoem/model.pdb and stop",
                 "Refine the model into cryoem/sample.ccp4 and stop"):
        assert _stop(text) == ("phenix.refine", None), (
            text, _stop(text))
    assert raw_advice_scanner.map_file_names(
        "Refine a/b/half_map_1.mrc.gz, cryoem_map.CCP4 and m.pdb"
        " with full.map") == [
            "half_map_1.mrc.gz", "cryoem_map.CCP4", "full.map"]
    assert raw_advice_scanner.map_file_names("refine the model") == []
    # a folder is no map file, whatever its name ends in
    assert raw_advice_scanner.map_file_names(
        "Use cryoem.ccp4/ for output and maps.mrc\\x.pdb") == []
    text = "Use cryoem.ccp4/ for output; refine model.pdb and stop."
    assert _stop(text) == ("phenix.refine", None), (text, _stop(text))
    # the name of a map is read by itself: it makes no phrase with
    # the words of the text ("density modification" and "map1.ccp4"
    # are not the modification of a map)
    text = "Use map1.ccp4. Stop after density modification"
    assert _stop(text) == ("phenix.autobuild_denmod", None), (
        text, _stop(text))
    assert raw_advice_scanner.map_file_names(None) == []
    # a program's name in the name of a map does not say X-ray
    text = "Refine the model into phaser_map.mrc and stop"
    assert _stop(text) == ("phenix.real_space_refine", None), (
        text, _stop(text))


def _context(text, directives=None):
    return _quiet(plan_generator._build_context, user_advice=text,
                  available_files=_FILES, directives=directives)


def _offered(text):
    """(state, programs) of the engine after xtriage, with no
    directives: only its own reading of the advice decides."""
    state = _quiet(
        workflow_state.detect_workflow_state, [dict(_XTRIAGE)],
        _FILES, directives={},
        session_info={"user_advice": text}, files_local=False)
    return state["state"], sorted(state["valid_programs"])


def test_a_name_still_tells_what_the_file_is():
    """The words that say the model is placed are looked for in the
    text as it is, as before: "continue with refine_001.pdb" names
    a refined model, so the model is placed, where "continue with
    sample.pdb" says nothing.  No request is read from such a name
    (no rebuild from autobuild_1.pdb, no polder map), and a word
    for MR in a name is no request for MR, so it no longer keeps
    the model from being taken as placed."""
    # placed, as before, in the plan context, the plan and the engine
    for text in ("continue with refine_001.pdb",
                 "use refine_001.pdb and refine_001.mtz",
                 "improve autobuild_1.pdb",
                 "look at 1aba_polder_omit.pdb"):
        for directives in (None, _quiet(
                directive_extractor.extract_directives_simple, text)):
            context = _context(text, directives)
            assert context["model_is_placed"] is True, (text, context)
            # ... and nothing is asked for by the name
            assert context["wants_rebuild"] is False, (text, context)
            assert context["wants_polder"] is False, (text, context)
        plan = _quiet(plan_generator.generate_plan, user_advice=text,
                      available_files=_FILES, directives=None,
                      cycle_number=0)
        assert plan.template_id == "refine_placed", (
            text, plan.template_id)
    assert _stop("continue with refine_001.pdb") == (None, None)
    assert _offered("continue with refine_001.pdb") == (
        "xray_refined", ["phenix.refine"]), _offered(
            "continue with refine_001.pdb")
    # a file with a name that tells nothing: not placed, as before
    assert _context("continue with sample.pdb")[
        "model_is_placed"] is False
    assert _offered("continue with sample.pdb") == (
        "xray_analyzed", ["phenix.model_vs_data"])
    # a word for MR in a name is no request for MR
    for text in ("refine PHASER.1.pdb",
                 "improve mr_solution/autosol_1.pdb by refinement",
                 "continue with refine_001.pdb from phaser_run/"
                 "phaser.1.mtz"):
        assert _context(text)["model_is_placed"] is True, text
        assert _offered(text)[0] == "xray_refined", (
            text, _offered(text))
    # the user's own word for MR still is one, and stands against
    # what a name tells
    for text in ("refine sample.pdb after molecular replacement",
                 "run phaser with refine_001.pdb, then refine",
                 "solve the structure with refine_001.pdb",
                 "run phaser with autobuild_1.pdb",
                 "solve the structure, see 1aba_polder_omit.pdb"):
        assert _context(text)["model_is_placed"] is False, text
        assert _offered(text)[0] == "xray_analyzed", (
            text, _offered(text))
    # A name also tells that the data are anomalous, as before: the
    # plan for data that are named so is one of experimental phasing
    # (it was one of prediction and molecular replacement while the
    # names of files were not looked at for this).
    phasing = ["data_assessment", "experimental_phasing",
               "build_and_refine", "final_refinement", "validation"]
    for text, data, stages in (
            ("Solve the structure with peak_sad.sca and seq.fa",
             "peak_sad.sca", phasing),
            ("Solve the structure with p9_mad.sca", "p9_mad.sca",
             phasing),
            ("Solve the structure with peak.sca and seq.fa", "peak.sca",
             None)):
        files = ["/w/" + data, "/w/seq.fa"]
        directives = _quiet(
            directive_extractor.extract_directives_simple, text)
        context = _quiet(plan_generator._build_context, user_advice=text,
                         available_files=files, directives=directives)
        assert context["has_anomalous_atoms"] is bool(stages), (
            text, context)
        plan = _quiet(plan_generator.generate_plan, user_advice=text,
                      available_files=files, directives=directives,
                      cycle_number=0)
        found = [s.id for s in plan.stages]
        if stages:
            assert found == stages, (text, found)
        else:
            assert "experimental_phasing" not in found, (text, found)
    # ... and asks for nothing: no MR-SAD from mr_sad_model.pdb
    assert _context("refine mr_sad_model.pdb")["wants_mr_sad"] is False


def test_what_is_no_file_name_is_read_as_before():
    """What is no name of a file is the user's text: a program
    name, a word before a blank.  A blank ends a name, so a title in
    quotes that ends in the name of a file still names its task, and
    (a stated limit) so does the MR of "MR model.pdb" in quotes: the
    client splits its list of files at blanks, so no file of a
    session has such a name."""
    clean = raw_advice_scanner.without_file_names
    for text, after in (
            ('Add a title: "Sharpening emd_6800.map"',
             "phenix.map_sharpening"),
            ('Add a title: "Map symmetry of denmod_map.ccp4"',
             "phenix.map_symmetry"),
            ("run phenix.refine on my model", "phenix.refine"),
            ("run phenix.map_sharpening", "phenix.map_sharpening"),
            ("use the MR method", "phenix.phaser")):
        assert _stop(text) == (after, None), (text, _stop(text))
    assert clean('refine "MR model.pdb"') == 'refine "MR x.pdb"'
    assert _stop('refine "MR model.pdb"') == (None, "phenix.refine"), (
        _stop('refine "MR model.pdb"'))
    # classify_intent reads the text it is given: its two callers,
    # in the directive reader, take the names out first
    direct = _quiet(intent_classifier.classify_intent,
                    "refine PHASER.1.pdb")
    assert direct["task_program"] == "phenix.phaser", direct
    cleaned = _quiet(intent_classifier.classify_intent,
                     clean("refine PHASER.1.pdb"))
    assert cleaned["task_program"] == "phenix.refine", cleaned


def test_without_file_names():
    """The function itself: what it replaces and what it leaves."""
    clean = raw_advice_scanner.without_file_names
    assert raw_advice_scanner.FILE_NAME_STAND_IN == "x"
    for text, want in (
            ("refine PHASER.1.pdb", "refine x.pdb"),
            ('refine "PHASER.1.pdb" against PHASER.1.mtz.',
             'refine "x.pdb" against x.mtz.'),
            # a ligand file to be fitted keeps the ligand's word of its
            # name (tst_fitted_file_is_a_ligand.py); the model's name,
            # with a program's name in its folder, asks for nothing
            ("fit lig.cif into AutoBuild_run_1_/overall_best.pdb",
             "fit ligand x.cif into x.pdb"),
            ("use ~/data/phaser/MR.1.pdb and ./a/b.mtz",
             "use x.pdb and x.mtz"),
            ("use C:\\runs\\phaser\\out.PDB", "use C:x.PDB"),
            ("/abs/dir.pdb/model.cif", "x.cif"),
            ("model=phaser.pdb xray_data.file_name=autosol.mtz",
             "model=x.pdb xray_data.file_name=x.mtz"),
            ("half_map_1.mrc,half_map_2.mrc", "x.mrc,x.mrc"),
            ("phaser_model.pdb;autobuild.mtz", "x.pdb;x.mtz"),
            ("(see phaser.pdb)", "(see x.pdb)"),
            ("e.g. phaser.pdb.", "e.g. x.pdb."),
            (u"refine \u201cphaser.pdb\u201d",
             u"refine \u201cx.pdb\u201d"),
            ("data.sca:FP,SIGFP", "x.sca:FP,SIGFP"),
            ("phaser.pdb.bak", "x.pdb.bak"),
            ("refine_001.pdb/", "x.pdb/"),
            ("phaser~1.pdb and phaser.pdb~", "x.pdb and x.pdb~"),
            ("~phaser/a.pdb and a\\~phaser\\b.mtz", "x.pdb and x.mtz"),
            # "+", "@" and "%" stand in names
            ("Refine /work/phaser+run/model.pdb", "Refine x.pdb"),
            ("fit ATP into picard+model.pdb", "fit ATP into x.pdb"),
            ("phenix.refine model_%d.pdb data.mtz",
             "phenix.refine x.pdb x.mtz"),
            ("use phaser@home.pdb", "use x.pdb"),
            # a packed file keeps the extension that says what it is
            ("density modify phaser_map.mrc.gz", "density modify x.mrc.gz"),
            ("half_map_1.CCP4.GZ and run.tar.gz", "x.CCP4.GZ and x.gz"),
            ("phaser.gz, a.gz.gz and a.pdb.gz.gz", "x.gz, x.gz and x.gz"),
            # ... and no other file does
            ("use mr.sad.mtz and phaser.pdb.mtz", "use x.mtz and x.mtz"),
            # what separates things ends a name
            ("data=/a+b/phaser.mtz,stop.pdb", "data=x.mtz,x.pdb"),
            ("phaser:model.pdb; refine(model.pdb)",
             "phaser:x.pdb; refine(x.pdb)"),
            ("fit ATP into picard(1).pdb", None),
            # a blank ends a name
            ('refine "MR model.pdb"', 'refine "MR x.pdb"'),
            ("the phaser model.pdb", "the phaser x.pdb"),
            # no name of a file
            ("run phenix.refine", None),
            ("run phenix.map_sharpening and phenix.map_to_model", None),
            ("phenix.pdbtools and phenix.cif_as_mtz", None),
            ("the .mtz file and the .pdb", None),
            ("run MR. Then refine.", None),
            ("a/b/c and ~/d", None),
            ("model.pdb-refine and model.pdbx", None),
            ("resolution 2.5 A, 3 cycles", None),
            ("", None)):
        got = clean(text)
        assert got == (text if want is None else want), (text, got)
        assert clean(got) == got, (text, got)
    # every extension of the scanner's list, in either case, and
    # exactly the names that the scanner itself finds
    extensions = raw_advice_scanner._FILE_EXTENSIONS
    assert len(extensions) >= 37 and "pdb" in extensions, extensions
    for extension in extensions:
        for ext in (extension, extension.upper()):
            assert clean("use phaser_1.%s here" % ext) == (
                "use x.%s here" % ext), ext
    text = ("refine PHASER.1.pdb with autosol/data.mtz, lig.cif "
            "and phenix.refine")
    assert sorted(raw_advice_scanner.scan_files_in_advice(text)) == [
        "PHASER.1.pdb", "data.mtz", "lig.cif"]
    assert clean(text) == "refine x.pdb with x.mtz, x.cif and phenix.refine"
    # anything that is not a string is returned as it is
    marker = object()
    for value in (None, 5, 2.5, ["a.pdb"], {"a": 1}, b"MR.pdb", marker):
        assert clean(value) is value, value


def test_a_model_reply_is_checked_without_the_file_names():
    """With a language model (a stand-in here), each step that reads
    the advice after the model's reply for a program, a method or a
    stop reads it without the names of files, as the reading without
    a model does.  For each step: a reply and a text whose file name
    would change the outcome, the same text with a file named
    sample, and the user's own request, which still counts."""
    stop = {"stop_conditions": {"stop_after_requested": True}}

    def after(program, **more):
        return {"stop_conditions": dict(more, after_program=program)}
    prefer = {"workflow_preferences": {
        "prefer_programs": ["phenix.autobuild"]}}
    cases = (
        # the last step (the intent of the workflow): MR-SAD
        ("refine mr-sad_model.pdb and stop after refine",
         "refine sample.pdb and stop after refine",
         after("phenix.refine", stop_after_requested=True)),
        # a program is grounded by the user's words, not by a name
        ("look at autobuild_1.pdb and tell me what you see",
         "look at sample.pdb and tell me what you see", prefer),
        ("look at PHASER.1.pdb and tell me what you see",
         "look at sample.pdb and tell me what you see",
         after("phenix.phaser")),
        # a stop that the model gives without a program is filled
        # in from the user's words
        ("look at phaser_out.pdb and stop after refinement",
         "look at sample.pdb and stop after refinement", stop),
        # ... and the program of that stop is not taken from a name
        ("look at PHASER.1.pdb and stop",
         "look at sample.pdb and stop", stop),
        ("check autobuild.pdb, then stop",
         "check sample.pdb, then stop", stop),
        # an explicit stop is one outside a file's name
        ("solve the structure with stop_after_phaser.pdb",
         "solve the structure with sample.pdb",
         after("phenix.phaser")),
        ("solve the structure with autosol and data.mtz,stop.pdb",
         "solve the structure with autosol and data.mtz,sample.pdb",
         after("phenix.autosol")),
        ("build a model into data.mtz,stop.pdb",
         "build a model into data.mtz,sample.pdb",
         after("phenix.autobuild")),
        # the experiment type is not read from a file's name
        ("density modify half_map_notes.pdb and stop",
         "density modify sample.pdb and stop",
         after("phenix.autobuild_denmod", stop_after_requested=True)),
        # ... but from its extension, also of a packed file
        ("density modify phaser_map.mrc.gz and stop",
         "density modify sample.mrc and stop",
         after("phenix.autobuild_denmod", stop_after_requested=True)),
        # a program is struck where the user rejects it, not where
        # the user rejects a file
        ("Solve the structure; skip phasertng.mtz",
         "Solve the structure; skip sample.mtz",
         {"stop_conditions": {"start_with_program": "phenix.phaser"}}),
    )
    for named, control, reply in cases:
        got = _with_model(named, json.loads(json.dumps(reply)))
        want = _with_model(control, json.loads(json.dumps(reply)))
        assert got == want, (named, got, want)
        # and with the user's own text given beside a processed one
        got = _with_model("Goal: as the user says.", json.loads(
            json.dumps(reply)), raw_advice=named)
        want = _with_model("Goal: as the user says.", json.loads(
            json.dumps(reply)), raw_advice=control)
        assert got == want, (named, "raw", got, want)
    # a program the model gives for a stop, found in the text only
    # inside the name of a file, is not kept (and not because both
    # sides of the comparisons above kept it)
    for text in ("look at PHASER.1.pdb and tell me what you see",
                 "look at sample.pdb and tell me what you see"):
        got = _with_model(text, after("phenix.phaser"))
        assert "after_program" not in (
            got.get("stop_conditions") or {}), (text, got)
    # ... and the same for a program the model says to prefer (the
    # one that is asked for is kept: below)
    for text in ("look at autobuild_1.pdb and tell me what you see",
                 "look at sample.pdb and tell me what you see"):
        got = _with_model(text, json.loads(json.dumps(prefer)))
        assert "prefer_programs" not in (
            got.get("workflow_preferences") or {}), (text, got)
    got = _with_model("run phaser on sample.pdb and tell me what you see",
                      after("phenix.phaser"))
    assert (got.get("stop_conditions") or {}).get(
        "after_program") == "phenix.phaser", got
    named = _with_model(cases[0][0], json.loads(json.dumps(cases[0][2])))
    assert not (named.get("workflow_preferences") or {}).get(
        "use_mr_sad"), named
    # the program of a stop is filled in from the user's own text,
    # when it is given beside a processed one, and from that text
    # without the names
    for named, control in (
            ("look at PHASER.1.pdb and stop",
             "look at sample.pdb and stop"),
            ("check autobuild.pdb, then stop",
             "check sample.pdb, then stop")):
        got = _with_model("Look at the model and stop.", json.loads(
            json.dumps(stop)), raw_advice=named)
        want = _with_model("Look at the model and stop.", json.loads(
            json.dumps(stop)), raw_advice=control)
        assert got == want, (named, got, want)
        assert got.get("stop_conditions") == {
            "stop_after_requested": True}, (named, got)
    filled = _with_model("Look at the model and stop.", json.loads(
        json.dumps(stop)), raw_advice="look at it and stop after phaser")
    assert (filled.get("stop_conditions") or {}).get(
        "after_program") == "phenix.phaser", filled
    packed = _with_model(
        "density modify phaser_map.mrc.gz and stop",
        after("phenix.autobuild_denmod", stop_after_requested=True))
    assert (packed.get("stop_conditions") or {}).get(
        "after_program") == "phenix.resolve_cryo_em", packed
    start = {"stop_conditions": {"start_with_program": "phenix.phaser"}}
    kept = _with_model("Solve the structure; skip phasertng.mtz",
                       json.loads(json.dumps(start)))
    assert (kept.get("stop_conditions") or {}).get(
        "start_with_program") == "phenix.phaser", kept
    struck = _with_model("Solve the structure; skip phaser",
                         json.loads(json.dumps(start)))
    assert "start_with_program" not in (
        struck.get("stop_conditions") or {}), struck
    # the model itself gets the text as it is, names included (the
    # processed text and the user's own, each with a name of its own)
    for raw_advice in (None, "and use autobuild_1.mtz, please"):
        prompts = []
        _with_model("refine PHASER.1.pdb", {}, raw_advice=raw_advice,
                    prompts=prompts)
        assert len(prompts) == 1, prompts
        assert "refine PHASER.1.pdb" in prompts[0], prompts[0][-300:]
        if raw_advice:
            assert raw_advice in prompts[0], prompts[0][-300:]
    # what the user asks for beside the names still counts
    asked = _with_model("run MR-SAD with search_model.pdb and data.mtz",
                        {})
    assert (asked.get("workflow_preferences") or {}).get(
        "use_mr_sad") is True, asked
    kept = _with_model(
        "run autobuild on my_model.pdb and tell me what you see",
        json.loads(json.dumps(prefer)))
    assert (kept.get("workflow_preferences") or {}).get(
        "prefer_programs") == ["phenix.autobuild"], kept
    stopped = _with_model(
        "solve the structure with my_model.pdb, stop after phaser",
        after("phenix.phaser"))
    assert (stopped.get("stop_conditions") or {}).get(
        "after_program") == "phenix.phaser", stopped


def test_the_values_are_read_from_the_text_as_it_is():
    """The readers of values get the text as it is: a resolution or
    a space group beside the name of a file is read as before, with
    and without a language model."""
    for text, value, from_model in (
            ("refine PHASER.1.pdb at 2.5 A resolution",
             {"resolution": 2.5}, None),
            ("refine PHASER.1.pdb, the space group is P 21 21 21",
             {"space_group": "P 21 21 21"},
             {"space_group": "P 21 21 21"}),
            ("refine phaser.pdb with unit cell 50 60 70 90 90 90",
             {"unit_cell": "50 60 70 90 90 90"},
             {"unit_cell": "50 60 70 90 90 90"})):
        control = text.replace("PHASER.1.pdb", "sample.pdb").replace(
            "phaser.pdb", "sample.pdb")
        got = _quiet(directive_extractor.extract_directives_simple, text)
        want = _quiet(directive_extractor.extract_directives_simple,
                      control)
        assert got == want, (text, got, want)
        assert got.get("program_settings") == {"default": value}, (
            text, got)
        # with a model that gives no value: the space group and the
        # unit cell are filled in from the text (a resolution is not,
        # as before)
        got = _with_model(text, {})
        assert got == _with_model(control, {}), text
        assert (got.get("program_settings") or {}).get(
            "default") == from_model, (text, got)


def test_the_time_is_linear():
    """An attempt starts only where no name character stands before,
    so long texts built to make a pattern search again and again
    take a time that grows with their length, not with its square:
    the longest (400,000 characters) is far under the limit."""
    clean = raw_advice_scanner.without_file_names
    families = (
        lambda n: "a/" * n,
        lambda n: "a." * n,
        lambda n: "a.pdb" * n,
        lambda n: "a.pd/" * n,
        lambda n: ".pdb" * n,
        lambda n: "a.pdb " * n,
        lambda n: "~/a.b-c/" * n + "x",
        lambda n: ("a" * 50 + ".") * n,
        lambda n: "\\a.pdb\\" * n,
    )
    worst = 0.0
    for family in families:
        text = family(400000)[:400000]
        best = None
        for attempt in range(3):
            start = time.time()
            clean(text)
            elapsed = time.time() - start
            best = elapsed if best is None else min(best, elapsed)
        worst = max(worst, best)
    assert worst < 5.0, worst


_TESTS = [
    test_refine_the_model_of_phaser_is_a_refinement,
    test_a_file_name_reads_as_any_other_name,
    test_what_stands_beside_the_name_is_still_read,
    test_a_name_still_tells_the_kind_of_experiment,
    test_a_name_still_tells_what_the_file_is,
    test_what_is_no_file_name_is_read_as_before,
    test_without_file_names,
    test_a_model_reply_is_checked_without_the_file_names,
    test_the_values_are_read_from_the_text_as_it_is,
    test_the_time_is_linear,
]


def run_all_tests():
    for fn in _TESTS:
        with the_real_classifier():
            fn()
    print("All %d tests passed." % len(_TESTS))
    return True


if __name__ == "__main__":
    p = f = 0
    only = sys.argv[1:]
    for fn in _TESTS:
        if only and fn.__name__ not in only:
            continue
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
