"""
Backward Compatibility Contract
================================

Single source of truth for the client <-> server interface.

Every field the server reads from session_info, and every field the server
returns to the client, is registered here.  Static analysis tests
(tst_contract_compliance.py) verify that the running code conforms.

See docs/guides/BACKWARD_COMPATIBILITY.md for the full plan.


HOW TO ADD A NEW SESSION_INFO FIELD
-------------------------------------
1. Add the entry to SESSION_INFO_FIELDS below (with the next version number).
2. In ai_agent.py (client), add it to the session_info dict in _query_agent().
3. On the server, access it ONLY via session_info.get("field", default).
   The default MUST match what you register here.
4. Run tst_contract_compliance.py to confirm.


HOW TO ADD A NEW RESPONSE FIELD
---------------------------------
1. Add the entry to RESPONSE_FIELDS below.
2. Ensure it is set in the graph state before output_node().
3. In ai_agent.py (client), access it via .get() or getattr() with a fallback.
4. Old clients that don't know about the field will simply ignore it.
5. NEVER remove an existing field -- old clients depend on them.
"""

# =========================================================================
# PROTOCOL VERSION
# =========================================================================

# Bump CURRENT when the client adds new session_info fields.
# Bump MIN_SUPPORTED only after a deprecation period (see BACKWARD_COMPATIBILITY.md).
#
# Invariant: CURRENT_PROTOCOL_VERSION must be >= the highest version
# in SESSION_INFO_FIELDS.  The validate_contract() function below
# checks this; tst_contract_compliance.py (and tst_protocol_version.py)
# fail if the invariant is violated, so drift is caught in CI.
#
# v116.10 Phase 2: bumped from 3 to 5 to match the v4 and v5 fields
# (plan_has_pending_stages, asu_copies) that were registered without
# updating this constant.
# v120: bumped 5 -> 6 for plan_current_unrun_lead_program (Option 2a), then
# 6 -> 7 for input_mtz_has_rfree (client-extracted R-free presence), then
# 7 -> 8 for mtz_rfree_map (per-file R-free map, v120.2 parity fix).
# 9 -> 11: from 11 the client's R-free facts
# (mtz_rfree_map, input_mtz_has_rfree) say that phenix.refine accepts the
# file's flags (mtz_inspector._flags_refine_accepts); older clients say
# that a column is named like flags.  11 also has client_capabilities
# (Voyager picard molecular replacement, sequence-file merging), which
# is read from any client that sends it, whatever its version.  (10 was
# reserved for the client_capabilities change and is not used: a client
# that sends 10 is treated like an older client, its map is not used.)
# 11 -> 12 for user_requested_stop.
# 12 -> 13 for user_requested_new_rfree_flags.
CURRENT_PROTOCOL_VERSION = 13
MIN_SUPPORTED_PROTOCOL_VERSION = 1

# The first client version whose R-free facts are checked with the routine
# phenix.refine uses (see above).  The graph gives mtz_rfree_map to the
# command builder only for such a client.
RFREE_FACTS_CHECKED_FROM_VERSION = 11


# =========================================================================
# CLIENT -> SERVER: session_info fields
# =========================================================================
#
# Each entry: (field_name, default_value, added_version, description)
#
# Rules:
#   - The server MUST use  session_info.get(field, default)  for every access.
#   - The default here must produce correct (if degraded) behavior when the
#     field is absent (i.e. when an old client doesn't send it).
#   - Fields must never be removed.  Mark as deprecated if no longer used.
#
# NOTE on mutable defaults: The _normalize function below calls copy() on
# dict/list defaults, so registering {} or [] here is safe.
#
# ---------------------------------------------------------------------------
# REGISTERING A FIELD HERE DOES NOT MAKE IT CROSS THE BOUNDARY.
#
# session_info is not transported as a whole.  It passes through TWO
# EXPLICIT ALLOW-LISTS, and a field absent from either is dropped
# silently -- normalize_session_info then supplies the default and
# nothing looks wrong:
#
#     ai_agent.py        session_info["x"] = ...            (produce)
#     api_client.build_session_state                        (COPY: allow-list 1)
#     api_client.build_request_v2                           (passes session_state
#                                                            through unchanged)
#     run_ai_agent.run   session_info["x"] = session_state["x"]
#                                                           (COPY: allow-list 2)
#     perceive / consumers  session_info.get("x", default)  (consume)
#
# THERE USED TO BE A THIRD.  build_request_v2 rebuilt session_state
# field by field -- a second allow-list twenty lines after
# build_session_state built the dict, adding nothing and sanitizing
# nothing.  ELEVEN declared-and-consumed fields were lost there across
# two audits, including two fixes that had been made and marked
# verified: client_protocol_version ("the server saw v1 for every
# client") and log_program (the entire purpose of protocol v9, which
# had therefore never once worked).  Both were applied at allow-list 1
# and discarded at the second, while a check that searched
# api_client.py for the field name passed.
#
# That block now passes session_state through, applying only coercions
# and derived flags.  Do not reintroduce an enumeration there.
#
# So this list is neither necessary nor sufficient for transport:
#
#   - Some declared fields travel as TOP-LEVEL request arguments instead,
#     not via session_state: experiment_type, directives, best_files,
#     rfree_mtz, force_retry_program, recovery_strategies,
#     plan_has_pending_stages.
#   - build_session_state also carries fields NOT declared here, e.g.
#     structure_model, strategy_memory, validation_history, user_advice.
#
# Eleven defects of exactly this shape have been found across two audits.
#
# WHEN ADDING A FIELD: add ALL THREE copies, then run
#     phenix_regression/ai_tools/tst_session_state_round_trip.py
# which asserts that every field build_session_state produces arrives in
# the request.  It is the only check here that tests the VALUE crossing
# rather than the NAME appearing -- a source scan is satisfied by a line
# in the wrong function.
#
# Also run tests/tst_transport_surfaces.py.
# ---------------------------------------------------------------------------

SESSION_INFO_FIELDS = [
    # --- v1: original fields ------------------------------------------------
    ("experiment_type",        "",    1,
     "Experiment type string: 'xray' or 'cryoem'"),

    ("best_files",             {},    1,
     "Dict of category -> best file path, from BestFilesTracker"),

    ("rfree_mtz",              None,  1,
     "Locked R-free MTZ file path (str or None)"),

    ("directives",             {},    1,
     "Parsed user directives dict (stop conditions, preferences, etc.)"),

    # --- v2: error recovery & user interaction ------------------------------

    # NOT TRANSPORTED (audit, 2026-08): set by the client, carried by
    # neither allow-list, read by nothing on the server.  Left declared
    # so that removing it is a deliberate decision rather than a silent
    # one -- wire it or drop it.
    ("rfree_resolution",       None,  2,
     "Resolution limit of R-free flags in Angstroms (float or None)"),

    ("force_retry_program",    None,  2,
     "One-shot forced program name for error recovery (str or None)"),

    ("recovery_strategies",    {},    2,
     "Dict of filename -> list of recovery strategy dicts"),

    ("explicit_program",       None,  2,
     "User-requested program extracted from project advice (str or None)"),

    ("advice_changed",         False, 2,
     "True when user provided new advice on resume; suppresses AUTO-STOP for one cycle"),

    ("bad_inject_params",      {},    2,
     "Dict of program_name -> set of parameter names to blacklist from injection"),

    # --- v3: client-side pre-extraction for server parity -------------------
    ("unplaced_model_cell",    None,  3,
     "Pre-extracted CRYST1 unit cell as [a, b, c, alpha, beta, gamma] or None"),

    # NOT TRANSPORTED (audit, 2026-08): same as rfree_resolution --
    # produced client-side, no carrier, no consumer.
    ("model_hetatm_residues",  None,  3,
     "Pre-extracted HETATM residues as [[chain, resseq, resname], ...] or None"),


    ("client_protocol_version", 1,    3,
     "Protocol version of the sending client (int). "
     "Defaults to 1 for clients that predate this field."),

    # --- v4: goal-directed plan status ------------------------------------
    ("plan_has_pending_stages", False, 4,
     "True when the plan has stages still pending "
     "with programs that could run. Suppresses "
     "AUTO-STOP so the plan can drive the workflow."),

    # --- v5: ASU copy count (v115.04) ------------------------------------
    ("asu_copies",              None,  5,
     "Number of copies in the ASU (int or None). "
     "From user directives or xtriage log analysis."),

    # --- v6: Option 2a reactive-deviation hold (v120) --------------------
    ("plan_current_unrun_lead_program", "", 6,
     "Lead program (programs[0], e.g. phenix.autobuild) of the current "
     "ACTIVE plan stage when that stage has not run yet.  PERCEIVE injects "
     "it into valid_programs so a stage held active by a reactive deviation "
     "gets its lead program offered next cycle.  Empty string when there is "
     "no such program."),

    # --- v7: client-extracted input-MTZ R-free presence (v120) -----------
    ("input_mtz_has_rfree", None, 7,
     "Tri-state bool: whether the INPUT data MTZ already contains an R-free "
     "flag array (True), confirmed lacks one (False), or is undetermined "
     "(None).  Extracted CLIENT-side by ai_agent.py (inspect_mtz on the "
     "original data MTZ) because the server cannot read client file paths.  "
     "The graph (graph_nodes) does not pass it to the builder, so it has "
     "no effect on the command; command_builder._input_mtz_rfree_state "
     "would read it only when the selected file has no entry in "
     "mtz_rfree_map (docs/ARCHITECTURE.md, R-free generate guard).  None for old clients that predate "
     "this field.  (From version 11, RFREE_FACTS_CHECKED_FROM_VERSION: "
     "flags that phenix.refine accepts.)"),

    # --- v8: per-file R-free map (v120.2) --------------------------------
    ("mtz_rfree_map", None, 8,
     "Dict {mtz path: bool or None} giving, for every LOCAL MTZ the client "
     "sees (original inputs AND intermediate outputs like PHASER.1.mtz), "
     "whether it contains an R-free flag array (from version 11, "
     "RFREE_FACTS_CHECKED_FROM_VERSION: flags that phenix.refine accepts; "
     "the graph gives the map to the builder only for such clients, while "
     "no rfree_mtz is locked and no phenix.refine run has failed for want "
     "of flags or with an unknown message about R-free flags).  "
     "Extracted CLIENT-side by "
     "ai_agent.py each cycle (the server cannot read client paths, so this is "
     "how server and local builds stay identical).  command_builder's R-free "
     "guard looks up the SELECTED data MTZ's path here for a per-file, "
     "parity-safe answer; this supersedes the original-input-only scalar "
     "input_mtz_has_rfree for the actually-refined file.  None as an entry: "
     "the file could not be inspected.  The paths are written as the "
     "client keeps the session's files; the key '/' "
     "(mtz_inspector.RFREE_MAP_BY_PATH, value None) "
     "tells such a map from one of a client before "
     "mtz_inspector.rfree_map_for_files, which sends base names only.  "
     "Each base name is a key too, with the answer such a client sent "
     "(that of the first file of the name), for servers that look up "
     "base names.  None/absent when the client sees "
     "no MTZ."),

    # --- v9: the client tells the server what it ran ------------------------
    # log_content is "Log text from previous command".  The dispatching
    # client knows exactly which program produced it -- _execute_command
    # writes the log as "%s_%s.log" % (program, cycle) -- yet the server
    # re-derives it by matching markers against the log text, which is
    # wrong on 10 of 19 real logs.  Observed consequence: a phenix.refine
    # log labelled phenix.molprobity satisfied the validation_done guard
    # in analyze_metrics_trend, which exists to stop the agent declaring
    # success before validation has run.
    #
    # Both default to None: a client that does not send them (an older
    # client, or a GUI-invoked analysis) leaves the server to infer as
    # before.  Nothing requires a client to send a registered field.
    ("log_program",            None,  9,
     "Program that produced log_content, from the dispatching client "
     "(str or None)"),

    ("log_cycle",              None,  9,
     "Cycle number that produced log_content (int or None)"),

    # --- Protocol 11: what the client can run ---------------------------------------
    # The protocol version cannot gate a new program: the client takes
    # CURRENT_PROTOCOL_VERSION from the cctbx it is installed with, so a
    # client with new cctbx and old phenix would claim support it lacks.
    # The capability list is produced by phenix code (programs/ai_agent.py)
    # that also contains the support itself.
    #   "voyager_mr": the client stages inputs for phenix.voyager.picard and
    #                 recognises its results (see agent/mr_routing.py).
    #   "merge_sequence_files": the client merges several seq_file=
    #                 arguments into one file, for a program that reads one
    #                 (multiple_with_capability in programs.yaml).
    # Default []: an old client gets the programs it always had.
    ("client_capabilities",    [],    11,
     "List of capability names the client supports (list of str); "
     "[] for clients that predate this field"),

    # --- v12: the user asked for a stop -------------------------------------
    # "Refine twice, then stop": the stop is in the user's own words but
    # in no directive (the advice preprocessor writes "Stop Condition:
    # None" and after_program cannot express it).  With stages of the plan
    # still pending, or STOP not among the valid programs of the step, the
    # PLAN node replaced the LLM's STOP by another program, and a third
    # refinement ran.  The client sets this from the user's own advice
    # text; the PLAN node then lets an LLM STOP stand
    # (graph_nodes.program_instead_of_stop, stop_stands_for_user).  It
    # adds no stop of its own.  An older client does not send it and gets
    # the replacement as before.
    ("user_requested_stop",    False, 12,
     "True when the user's own advice asks for a stop (the client "
     "sets it also for \"Just run X\" and for a conditional request "
     "such as \"stop when R-free is below 0.25\", whose condition is "
     "not checked here). An LLM STOP is then kept, even when the plan "
     "has pending stages or STOP is not among the valid programs, "
     "once a program has succeeded under that advice and the user's "
     "own conditions for the end of the run in the directives are "
     "met: the program to stop after has succeeded and a ligand it "
     "fitted is in a refined model; max_refine_cycles refinements "
     "have run, or each target given (r_free_target, map_cc_target) "
     "is reached (graph_nodes.session_info_for_stop, "
     "user_stop_condition_pending)."),

    # --- v13: the user asked for new R-free flags ---------------------------
    # The language model writes generate_rfree_flags=True into the
    # directives also when the user said nothing of R-free flags, and
    # the first refinement then replaced the flags of a data file that
    # has them.  The client sets this from the user's own advice text
    # (command_builder.asks_for_new_rfree_flags); the server gets the
    # rewritten advice only.  Default None: a client that does not send
    # it gets new flags whenever a directive sets them, as before.
    ("user_requested_new_rfree_flags", None, 13,
     "False when the user's own advice does not speak of R-free flags "
     "(the client's reader gives that answer or none; bool or None).  "
     "For a data file that has "
     "R-free flags, while no file is locked: True, new flags are "
     "made; False, the file's flags are kept whatever the directives "
     "say; None, a directive decides.  A file without flags gets "
     "them, and a locked file keeps its own, whatever is sent "
     "(command_builder._apply_invariants)."),
]

# Convenience lookup: field_name -> (default, version, description)
_SESSION_INFO_LOOKUP = {
    name: (default, ver, desc)
    for name, default, ver, desc in SESSION_INFO_FIELDS
}


# =========================================================================
# CLIENT -> SERVER: top-level decide_next_step() arguments
# =========================================================================
#
# These are the positional/keyword arguments the client passes.
# The graph entry point unpacks them into the initial state dict.

DECIDE_NEXT_STEP_ARGS = [
    ("log_content",        str,   ""),
    ("history",            list,  []),
    ("files",              list,  []),
    ("guidelines",         str,   ""),
    ("session_resolution", float, None),   # float or None
    ("session_info",       dict,  {}),
    ("abort_on_red_flags", bool,  True),
    ("abort_on_warnings",  bool,  False),
]


# =========================================================================
# SERVER -> CLIENT: history_record response fields
# =========================================================================
#
# Rules:
#   - New fields may be added freely (old clients use .get() / getattr()).
#   - Existing fields must NEVER be removed or renamed.
#   - Semantics of existing fields must not change.

RESPONSE_FIELDS = [
    "next_move",           # dict  -- see NEXT_MOVE_FIELDS
    "debug_log",           # list[str]
    "events",              # list[dict]
    "experiment_type",     # str
    "stop_reason",         # str or None
    "abort_message",       # str or None
    "red_flag_issues",     # list
    "warnings",            # list[str] -- deprecation / advisory messages
]

NEXT_MOVE_FIELDS = [
    "command",             # str: the phenix command to run
    "program",             # str: program name (e.g. "phenix.refine")
    "explanation",         # str: LLM reasoning text
    "strategy",            # dict: the strategy block the server chose
]


# =========================================================================
# CLIENT -> SERVER: history entry fields
# =========================================================================
#
# Each element of the `history` list should have these fields.

HISTORY_ENTRY_FIELDS = [
    ("cycle_number", int,  0),
    ("program",      str,  ""),
    ("command",      str,  ""),
    ("result",       str,  ""),
    ("output_files", list, []),
    ("analysis",     dict, {}),
]


# =========================================================================
# GRAPH STATE: fields copied from session_info to top-level state
# =========================================================================
#
# The graph entry point (REST handler or LocalAgent) copies these fields
# from session_info into top-level state keys so that graph nodes can
# access them as  state.get("directives")  rather than going through
# session_info.  This is documented here for clarity.
#
# If you add a new entry here, the graph entry point must be updated to
# copy it, AND the field must also be in SESSION_INFO_FIELDS above.

STATE_PROMOTED_FIELDS = [
    "directives",          # Copied to top-level for convenience
    "bad_inject_params",   # Copied to top-level for convenience
]


# =========================================================================
# RUNTIME HELPERS
# =========================================================================

def normalize_session_info(session_info):
    """
    Ensure all registered fields exist in session_info with safe defaults.

    Call this once at the top of perceive() to make the rest of the server
    code safe against old clients that omit newer fields.

    Mutable defaults (dict, list) are shallow-copied to avoid cross-request
    contamination.
    """
    import copy
    for field_name, default, _version, _desc in SESSION_INFO_FIELDS:
        if field_name not in session_info:
            # Copy mutable defaults so they aren't shared across calls
            if isinstance(default, (dict, list)):
                session_info[field_name] = copy.copy(default)
            else:
                session_info[field_name] = default
    return session_info


def check_client_version(session_info):
    """
    Protocol version gate.

    Returns:
        None                -- client is acceptable (continue normally)
        (str, str, dict)    -- (stop_reason, message, next_move) for rejection

    The caller (perceive or the REST handler) should check the return value
    and set state["stop"] = True with the returned next_move if not None.
    """
    client_version = session_info.get("client_protocol_version", 1)

    if client_version < MIN_SUPPORTED_PROTOCOL_VERSION:
        message = (
            "This version of PHENIX (AI Agent protocol v%d) is no longer "
            "supported by the server (minimum: v%d). "
            "Please update PHENIX to continue using the AI Agent."
            % (client_version, MIN_SUPPORTED_PROTOCOL_VERSION)
        )
        next_move = {
            "command": "STOP",
            "program": "STOP",
            "explanation": message,
        }
        return ("unsupported_client", message, next_move)

    return None


def get_deprecation_warnings(session_info):
    """
    Return a list of warning strings for the client, or [].

    Warnings are advisory -- the server still processes the request.
    The client should print them to the log so the user sees them.
    """
    warnings = []
    client_version = session_info.get("client_protocol_version", 1)

    if client_version < CURRENT_PROTOCOL_VERSION:
        warnings.append(
            "Your PHENIX AI Agent uses protocol v%d (current: v%d). "
            "Consider updating PHENIX for the best experience."
            % (client_version, CURRENT_PROTOCOL_VERSION)
        )

    return warnings


def validate_contract():
    """Check that contract.py's protocol-version constants are internally consistent.

    Catches drift between CURRENT_PROTOCOL_VERSION and the highest version
    registered in SESSION_INFO_FIELDS.  Returns (ok, errors) so callers
    can decide how to handle violations — tests assert on the result,
    runtime code can log and proceed.

    Returns:
        (bool, list[str]):  (True, []) if all invariants hold.
                            (False, [...]) with one message per violation.

    Invariants checked:
      1. CURRENT_PROTOCOL_VERSION >= max version in SESSION_INFO_FIELDS
         (otherwise old clients comparing against CURRENT get wrong warnings,
         and the documented protocol-version contract is broken)
      2. MIN_SUPPORTED_PROTOCOL_VERSION <= CURRENT_PROTOCOL_VERSION
         (otherwise no client can ever satisfy MIN at the current protocol)
      3. MIN_SUPPORTED_PROTOCOL_VERSION >= 1
         (versions start at 1; 0 or negative is undefined)
    """
    errors = []

    if SESSION_INFO_FIELDS:
        max_field_version = max(
            ver for _, _, ver, _ in SESSION_INFO_FIELDS)
        if CURRENT_PROTOCOL_VERSION < max_field_version:
            errors.append(
                "CURRENT_PROTOCOL_VERSION (%d) is less than the highest "
                "registered field version (%d). Bump "
                "CURRENT_PROTOCOL_VERSION to at least %d when adding "
                "new fields." % (CURRENT_PROTOCOL_VERSION,
                                 max_field_version, max_field_version))

    if MIN_SUPPORTED_PROTOCOL_VERSION > CURRENT_PROTOCOL_VERSION:
        errors.append(
            "MIN_SUPPORTED_PROTOCOL_VERSION (%d) is greater than "
            "CURRENT_PROTOCOL_VERSION (%d). No client could ever "
            "satisfy this." % (MIN_SUPPORTED_PROTOCOL_VERSION,
                               CURRENT_PROTOCOL_VERSION))

    if MIN_SUPPORTED_PROTOCOL_VERSION < 1:
        errors.append(
            "MIN_SUPPORTED_PROTOCOL_VERSION (%d) is less than 1. "
            "Protocol versions start at 1."
            % MIN_SUPPORTED_PROTOCOL_VERSION)

    return (len(errors) == 0, errors)
