"""
LangGraph Node Functions for PHENIX AI Agent.

Nodes:
- perceive: Extract metrics from log, build metrics history
- plan: Decide next action (LLM), with auto-stop on plateau
- build: Construct command from intent (templates)
- validate: Validate command (files, workflow state, duplicates)
- fallback: Mechanical auto-selection when LLM fails
- output_node: Prepare response for client

The unified CommandBuilder is the single build/fallback command path.
"""

from __future__ import absolute_import, division, print_function
import bisect
import json
import math
import re
import os

# Centralized pattern utilities
from libtbx.langchain.agent.pattern_manager import (
    patterns,
    extract_cycle_number,
    extract_all_numbers,
)

# Event logging for transparency
from libtbx.langchain.agent.event_log import EventType

# The words of the advice (which word rejects, what a residue code
# is).  (In both forms, as the other readers of the advice import
# it: a test that stands in for the libtbx.langchain.agent package
# has no such module there.)
try:
    from libtbx.langchain.agent import advice_words
except ImportError:
    from agent import advice_words

# Import from libtbx.langchain
from libtbx.langchain.agent.template_builder import TemplateBuilder

from libtbx.langchain.agent.metrics_analyzer import (
    derive_metrics_from_history,
    analyze_metrics_trend,
    get_latest_resolution,
)
from libtbx.langchain.utils.run_utils import _coerce_resolution

from libtbx.langchain.agent.workflow_state import (
    detect_workflow_state,
    validate_program_choice
)

from libtbx.langchain.knowledge.prompts_hybrid import get_planning_prompt

from libtbx.langchain.agent.rules_selector import select_action_by_rules

# Retained for backward compatibility: the build/fallback nodes no longer
# branch on this flag (the unified CommandBuilder is the only path).  Kept
# defined and True so any out-of-module importer still resolves it.
USE_NEW_COMMAND_BUILDER = True

def _get_command_builder():
    """Lazy-load CommandBuilder and CommandContext classes to avoid circular imports."""
    from libtbx.langchain.agent.command_builder import CommandBuilder, CommandContext
    return CommandBuilder, CommandContext


def _get_most_recent_file(file_list):
    """
    Get the most recent file from a list based on cycle numbering.

    For files with numbered suffixes (e.g., rsr_011_real_space_refined_000.pdb),
    prefers higher cycle numbers (the first number, e.g., 011).
    Falls back to modification time.

    Uses centralized cycle extraction from pattern_manager for consistency
    across all parts of the agent.

    Args:
        file_list: List of file paths

    Returns:
        str: Most recent file path, or None if list is empty
    """
    if not file_list:
        return None
    if len(file_list) == 1:
        return file_list[0]

    # Sort by cycle number (descending), then all numbers, then path string.
    # NOTE: path is used as a deterministic tiebreaker instead of mtime so that
    # local and server execution produce identical results (server cannot stat
    # client files).  For numbered outputs like refine_001_001.pdb the cycle
    # number and embedded numbers already cover real ordering; path only
    # matters when those are tied, which is essentially identical files.
    def sort_key(path):
        # Primary: cycle number (for cross-cycle comparison)
        cycle = extract_cycle_number(path, default=0)
        # Secondary: all numbers as tuple (for within-cycle comparison)
        all_nums = extract_all_numbers(path)
        return (cycle, all_nums, path)

    sorted_files = sorted(file_list, key=sort_key, reverse=True)
    return sorted_files[0]


# =============================================================================
# YAML MODE CONFIGURATION
# =============================================================================
# These are now True by default to use YAML-driven logic.
# Set to False to use legacy hardcoded logic.

USE_YAML_WORKFLOW = True     # Use workflows.yaml for state detection
USE_YAML_METRICS = True      # Use metrics.yaml for trend analysis
USE_RULES_SELECTOR = False   # Use rules-based selection (no LLM) - off by default

def set_yaml_mode(enabled=True):
    """
    Enable or disable YAML-driven mode globally.

    When enabled:
    - Workflow state detection uses workflows.yaml
    - Metrics trend analysis uses metrics.yaml thresholds

    Note: This does NOT affect LLM vs rules selection.
    Use set_rules_only_mode() for that.

    Args:
        enabled: True to enable YAML mode, False for legacy hardcoded mode
    """
    global USE_YAML_WORKFLOW, USE_YAML_METRICS
    USE_YAML_WORKFLOW = enabled
    USE_YAML_METRICS = enabled


def set_rules_only_mode(enabled=True):
    """
    Enable or disable rules-only mode (no LLM).

    When enabled, the agent uses deterministic rules from YAML
    to select programs instead of calling an LLM.

    Args:
        enabled: True for rules-only, False for LLM-based selection
    """
    global USE_RULES_SELECTOR
    USE_RULES_SELECTOR = enabled


builder = TemplateBuilder()


def _names_of_several_files(paths):
    """
    The base names that more than one of the files have.

    Parameters
    ----------
    paths : list
      File paths (entries that are not strings are skipped).

    Returns
    -------
    list of str
      The base names with two or more different paths, sorted.
    """
    found = {}
    for path in paths or []:
        if path and isinstance(path, str):
            path = os.path.normpath(path)
            name = os.path.basename(path)
            if name not in found:
                found[name] = set()
            found[name].add(path)
    return sorted(name for name, group in found.items() if len(group) > 1)


# What the reader of data and flags that phenix.refine uses
# (iotbx.extract_xtal_data, iotbx.reflection_file_utils) says when it
# cannot use a file's R-free flags.  A phenix.refine failure that
# recoverable_errors.yaml does not know is about the flags when it has
# one of these.
RFREE_FAILURE_PHRASES = (
    "array of R-free flags",
    "arrays of R-free flags",
    "Suitability test for R-free flags",
    "Bad free-r flags",
    "R-free flags not compatible",
)


def _failure_is_about_rfree(result):
    """Say whether the text of a failed run has one of
    RFREE_FAILURE_PHRASES (compared without regard to case)."""
    lowered = result.lower()
    return any(phrase.lower() in lowered for phrase in RFREE_FAILURE_PHRASES)


def _builder_notes_to_warnings(state, builder):
    """Put what the command builder has to tell the user
    (CommandBuilder.get_user_notes(): a data file that was not used, a
    setting that was removed) in state["warnings"], which the client
    prints at every verbosity; the build log lines are shown at verbose
    only.

    The sentences an earlier build of this cycle added
    (state["builder_notes"]) are taken out first: they were about a
    command that was not run.  A sentence already in the list is not
    added again.

    Parameters
    ----------
    state : dict
      The graph state.
    builder : CommandBuilder or None
      The builder after build(); None only takes the earlier sentences
      out.

    Returns
    -------
    dict
      The state (a copy when something changed).
    """
    earlier = list(state.get("builder_notes") or [])
    warnings = [w for w in (state.get("warnings") or [])
                if w not in earlier]
    added = []
    if builder is not None:
        for note in builder.get_user_notes():
            if note not in warnings:
                warnings.append(note)
                added.append(note)
    if not earlier and not added:
        return state
    return {**state, "warnings": warnings, "builder_notes": added}


def _rfree_map_for_builder(session_info, history, available_files=None,
                           names_of_several_files=None):
    """The client's per-file R-free map, when the builder is to use it.

    mtz_rfree_map says for each MTZ file the client could read whether
    it has R-free flags.  The builder uses the entry of the file that is
    refined to decide whether phenix.refine is told to generate flags
    (command_builder._input_mtz_rfree_state).

    None is returned, so the command is built as without the map,
    - when a file with R-free flags is locked (rfree_mtz): the lock
      decides;
    - when the client is older than
      contract.RFREE_FACTS_CHECKED_FROM_VERSION: its entries only say
      that a column is named like flags; using them could make a run
      that completes today with generated flags stop on a column that
      phenix.refine rejects;
    - when a phenix.refine run of this session stopped because it found
      no R-free flags (rfree_flags_missing in recoverable_errors.yaml),
      or failed in a way that recoverable_errors.yaml does not know
      with a message about R-free flags (_failure_is_about_rfree): the
      entries are not relied on after that and flags are generated, as
      before the map was used.  (Any other failure, a ligand without
      restraints for one, says nothing about the flags and does not
      cost them.)

    An entry whose key is a base name that two different files of the
    session have is left out: it says nothing on which of them the
    client read (in a map of an older client, keyed by base names; and
    in a map of a current client, mtz_inspector.rfree_map_for_files,
    where under a base name is the older client's entry, that of the
    first file of the name).  The other entries of a current client's
    map are keyed by the files' paths, and the builder looks up the path
    of the file it refines (mtz_inspector.rfree_map_entry).  An entry
    of such a map whose key names a folder is one file's own answer and
    stays, also where this system reads the whole path as a base name
    that several files have (a Windows path on a server that splits
    paths at "/" only), and also for a file that perceive left out.

    Parameters
    ----------
    session_info : dict
      The client's session_info.
    history : list of dict
      The session's history entries.
    available_files : list of str
      The session's files.
    names_of_several_files : list of str
      Base names that perceive found for more than one file before it
      left files out (_names_of_several_files); a file that is left out
      there may be the one the client read.

    Returns
    -------
    dict or None
      The map {file path or base name: bool or None}, or None.
    """
    if session_info.get("rfree_mtz"):
        return None
    from libtbx.langchain.agent.contract import (
        RFREE_FACTS_CHECKED_FROM_VERSION)
    try:
        client_version = int(session_info.get("client_protocol_version", 1))
    except (TypeError, ValueError):
        client_version = 1
    if client_version < RFREE_FACTS_CHECKED_FROM_VERSION:
        return None
    from libtbx.langchain.agent.error_analyzer import get_analyzer
    from libtbx.langchain.agent.workflow_state import _is_failed_result
    for entry in history or []:
        if not isinstance(entry, dict) or \
                entry.get("program") != "phenix.refine":
            continue
        result = str(entry.get("result") or "")
        if not _is_failed_result(result):
            continue
        # (the error's key in knowledge/recoverable_errors.yaml, or None)
        error_type = get_analyzer()._detect_error_type(result)
        if error_type == "rfree_flags_missing" or (
                error_type is None and _failure_is_about_rfree(result)):
            return None
    rfree_map = session_info.get("mtz_rfree_map")
    if not isinstance(rfree_map, dict):
        return rfree_map
    several = set(_names_of_several_files(available_files))
    several.update(names_of_several_files or [])
    import ntpath
    from libtbx.langchain.agent.mtz_inspector import rfree_map_is_by_path
    by_path = rfree_map_is_by_path(rfree_map)
    given = {}
    for key, value in rfree_map.items():
        # (in a map by path, a key that names a folder is the path of one
        # file, not a base name; ntpath splits at "/" and at "\", so this
        # holds for a client on any system)
        is_path = by_path and ntpath.basename(key) != key
        if is_path or key not in several:
            given[key] = value
    return given

# Global LLM instance - initialized on first use
_llm = None
_llm_provider = None

# Supported providers -- imported from the single source of truth in
# core/llm.py so this layer can never drift from ai_agent.py's view.
try:
    from libtbx.langchain.core.llm import SUPPORTED_PROVIDERS
except ImportError:
    from core.llm import SUPPORTED_PROVIDERS


# =============================================================================
# LLM MANAGEMENT
# =============================================================================

def validate_provider(provider):
    """
    Validate that the provider is supported and properly configured.

    Returns:
        tuple: (is_valid, error_message)
    """
    if provider not in SUPPORTED_PROVIDERS:
        return False, "Unknown provider '%s'. Supported: %s" % (
            provider, ", ".join(SUPPORTED_PROVIDERS)
        )

    # Check API keys
    if provider == "google":
        if not os.getenv("GOOGLE_API_KEY"):
            return False, (
                "Provider 'google' requires GOOGLE_API_KEY environment variable.\n"
                "Set it with: export GOOGLE_API_KEY='your-key-here'"
            )
    elif provider == "openai":
        if not os.getenv("OPENAI_API_KEY"):
            return False, (
                "Provider 'openai' requires OPENAI_API_KEY environment variable.\n"
                "Set it with: export OPENAI_API_KEY='your-key-here'"
            )
    elif provider == "ollama":
        # Check if Ollama is reachable
        ollama_url = os.getenv("OLLAMA_BASE_URL", "http://localhost:11434")
        try:
            import urllib.request
            req = urllib.request.Request(ollama_url, method='HEAD')
            req.timeout = 2
            urllib.request.urlopen(req, timeout=2)
        except Exception:
            return False, (
                "Provider 'ollama' requires Ollama server running at %s.\n"
                "Either:\n"
                "  1. Start Ollama: ollama serve\n"
                "  2. Set OLLAMA_BASE_URL to point to your server\n"
                "  3. Use a different provider: provider='google' or provider='openai'"
            ) % ollama_url
    elif provider == "anthropic":
        if not os.getenv("ANTHROPIC_API_KEY"):
            return False, (
                "Provider 'anthropic' requires ANTHROPIC_API_KEY environment variable.\n"
                "Set it with: export ANTHROPIC_API_KEY='your-key-here'"
            )
    elif provider == "portkey":
        # portkey fronts Azure OpenAI via the Portkey gateway; both the
        # gateway key and base URL are required (checked here at validation
        # time, friendly message -- not a bare KeyError at call time).
        _missing = [n for n in ("PORTKEY_AZURE_API_KEY", "PORTKEY_BASE_URL")
                    if not os.getenv(n)]
        if _missing:
            return False, (
                "Provider 'portkey' requires environment variable(s): %s.\n"
                "Set them with: export PORTKEY_AZURE_API_KEY='...' "
                "PORTKEY_BASE_URL='...'"
            ) % ", ".join(_missing)

    return True, None


def get_planning_llm(provider=None):
    """
    Get or create the LLM for planning.

    Uses the existing get_llm_and_embeddings or get_expensive_llm from langchain_tools.
    The LLM is cached for reuse.

    Args:
        provider: LLM provider ("google", "openai", "ollama")

    Returns:
        tuple: (llm, error_message) - llm is None if there's an error
    """
    global _llm, _llm_provider

    if provider is None:
        provider = os.getenv("LLM_PROVIDER", "google")

    # Validate provider first
    is_valid, error = validate_provider(provider)
    if not is_valid:
        return None, error

    # Return cached LLM if same provider
    if _llm is not None and _llm_provider == provider:
        return _llm, None

    try:
        from libtbx.langchain.core.llm import get_expensive_llm

        # For Ollama, we need json_mode for structured output
        if provider == 'ollama':
            _llm, _ = get_expensive_llm(
                provider=provider,
                timeout=120,
                json_mode=True
            )
        else:
            # Google and OpenAI handle JSON well without special mode
            _llm, _ = get_expensive_llm(
                provider=provider,
                timeout=120,
                json_mode=False
            )

        _llm_provider = provider
        return _llm, None

    except ImportError as e:
        return None, "Missing LLM package for provider '%s': %s" % (provider, str(e))
    except Exception as e:
        return None, "Failed to initialize LLM for provider '%s': %s" % (provider, str(e))


# =============================================================================
# HELPER FUNCTIONS
# =============================================================================

def _log(state, msg):
    """
    Helper to add debug message to state.

    Writes to both:
    - debug_log (list of strings) for backward compatibility
    - events (list of dicts) for new event system
    """
    debug_log = list(state.get("debug_log", []))
    debug_log.append(msg)

    # Also emit as DEBUG event for new system
    events = list(state.get("events", []))
    events.append({"type": EventType.DEBUG, "message": msg})

    return {**state, "debug_log": debug_log, "events": events}


def _emit(state, event_type, **kwargs):
    """
    Helper to emit a structured event to state.

    Args:
        state: Current state dict
        event_type: EventType constant
        **kwargs: Event-specific data

    Returns:
        Updated state with new event
    """
    events = list(state.get("events", []))
    events.append({"type": event_type, **kwargs})
    return {**state, "events": events}


def _increment_attempt(state):
    """Record failed attempt and increment counter."""
    attempt = {
        "intent": state.get("intent", {}),
        "command": state.get("command", ""),
        "error": state.get("validation_error", "")
    }
    previous = list(state.get("previous_attempts", []))

    return {
        **state,
        "attempt_number": state.get("attempt_number", 0) + 1,
        "previous_attempts": previous + [attempt]
    }


def _files_are_local(available_files, sample_size=3):
    """
    Check whether available_files are on the local filesystem.

    Samples a few files and checks os.path.exists().  If none exist, the
    files are on a remote client and disk I/O should be skipped.

    Args:
        available_files: List of file paths
        sample_size: Number of files to sample (default 3); None for all

    Returns:
        bool: True if at least one file exists on disk
    """
    if not available_files:
        return False
    # Sample a few files (don't check all — could be thousands)
    for f in available_files[:sample_size]:
        if f and os.path.exists(f):
            return True
    return False


def _files_build_may_read(available_files, session_info):
    """
    The paths build and fallback may read from disk: the available files,
    the locked R-free flag file and the best files of the session.

    Args:
        available_files: List of file paths
        session_info: The session_info of the state (dict or None)

    Returns:
        list: The paths (str), in that order
    """
    info = session_info if isinstance(session_info, dict) else {}
    best_files = info.get("best_files")
    if not isinstance(best_files, dict):
        best_files = {}
    paths = list(available_files or [])
    paths.append(info.get("rfree_mtz"))
    for value in best_files.values():  # a path or a list of paths
        if isinstance(value, (list, tuple)):
            paths.extend(value)
        else:
            paths.append(value)
    return [p for p in paths if isinstance(p, str) and p]


def _filter_intermediate_files(available_files):
    """
    Filter out intermediate/temporary files that should not be used by the agent.

    Some clients track files from program-internal directories (e.g., TEMP0/
    inside ligandfit output). These intermediate files should not be available
    for command building.

    Args:
        available_files: List of file paths

    Returns:
        list: Filtered file list
    """
    # Directory components that indicate intermediate/temporary files
    temp_dir_markers = ("/TEMP", "/temp", "/TEMP0/", "/scratch/")

    # Filename prefixes for intermediate files
    temp_file_prefixes = ("EDITED_", "TEMP_")

    filtered = []
    for f in available_files:
        if not f:
            continue
        # Normalise separators so markers match on both Unix and Windows
        f_normalized = f.replace("\\", "/")
        # Skip files in temporary directories
        if any(marker in f_normalized for marker in temp_dir_markers):
            continue
        # Skip files with intermediate prefixes
        basename = os.path.basename(f)
        if any(basename.startswith(prefix) for prefix in temp_file_prefixes):
            continue
        filtered.append(f)

    return filtered


# =============================================================================
# PERCEIVE helpers — stop checks (imported from standalone module)
# =============================================================================

try:
    from libtbx.langchain.agent.perceive_checks import (
        check_directive_stop,
        check_consecutive_program_cap,
    )
except ImportError:
    from agent.perceive_checks import (
        check_directive_stop,
        check_consecutive_program_cap,
    )


# =============================================================================
# Shared resolution resolver
# =============================================================================

def resolve_session_resolution(state, workflow_state=None, metrics_history=None):
    """Single source of resolution truth for graph nodes.

    Both perceive() and build() need "the data resolution" to drive
    resolution-dependent decisions (the R-free stop target; auto-filled program
    parameters).  They used to resolve it differently -- perceive() looked at
    session_resolution then metrics history; build()'s nested find_resolution()
    looked at session_resolution then workflow_state, log_analysis, and a
    history-command regex.  Two chains on the same state can disagree (e.g.
    perceive() stops on a loose default while build() prepares parameters from a
    different value).  This unifies them.

    Priority (first hit wins):
      1. state["session_resolution"]  -- the per-cycle graph alias of
         session.data["resolution"] (see ARCHITECTURE section 48).
      2. workflow_state["resolution"] -- extracted from history analysis.
      3. state["log_analysis"]["resolution"] -- current cycle's log analysis.
      4. get_latest_resolution(metrics_history) -- most recent per-cycle metric
         resolution (structured; this is the source perceive() relied on).
      5. resolution=NN from a previous command string in history (last resort).

    Every candidate is passed through _coerce_resolution (shared with
    CommandContext.from_state): coerced via _safe_float so a stringized value
    cannot crash the downstream band lookup `lo <= resolution < hi` or the
    `round()`/`%.1f` auto-fill, and range-guarded 0.5 < res < 20 so a stray parse
    is rejected rather than propagated.  `workflow_state` and
    `metrics_history` are optional: a caller passes whatever it has in scope
    (perceive() has metrics_history; build() has workflow_state); a missing
    source is simply skipped.

    Returns (resolution_or_None, source_label).
    """
    # 1. Authoritative session value (the single source of truth's graph alias).
    sess = _coerce_resolution(state.get("session_resolution"))
    if sess is not None:
        return sess, "session"

    # 2. workflow_state (extracted from history analysis).
    if workflow_state is None:
        workflow_state = state.get("workflow_state", {}) or {}
    ws = _coerce_resolution(workflow_state.get("resolution"))
    if ws is not None:
        return ws, "workflow_state"

    # 3. Current log_analysis.
    analysis = state.get("log_analysis", {}) or {}
    la = _coerce_resolution(analysis.get("resolution"))
    if la is not None:
        return la, "log_analysis"

    # 4. Most recent per-cycle metric resolution (perceive()'s historical source).
    if metrics_history:
        mh = _coerce_resolution(get_latest_resolution(metrics_history))
        if mh is not None:
            return mh, "metrics_history"

    # 5. resolution=NN in a previous command string (last resort).
    for entry in reversed(state.get("history", []) or []):
        cmd = entry.get("command", "") if isinstance(entry, dict) else ""
        m = re.search(r'resolution[=\s]+([\d.]+)', cmd, re.IGNORECASE)
        if m:
            val = _coerce_resolution(m.group(1))
            if val is not None:
                return val, "previous_command"

    return None, None


# =============================================================================
# NODE: PERCEIVE
# =============================================================================

def _mr_routing():
    """Import agent/mr_routing.py (server and client import paths)."""
    try:
        from libtbx.langchain.agent import mr_routing
    except ImportError:
        from agent import mr_routing
    return mr_routing


def _mr_routing_info(state):
    """What mr_routing needs from the graph state, in one dict."""
    si = state.get("session_info", {}) or {}
    return {
        "client_capabilities": si.get("client_capabilities") or [],
        "explicit_program": si.get("explicit_program"),
        "directives": state.get("directives") or {},
    }


def perceive(state):
    """
    Node A: Extract metrics from log text and build metrics history.

    This node:
    1. Derives metrics_history from the history backpack
    2. Extracts metrics from the current log
    3. Appends current metrics to history
    4. Analyzes trends for plateau detection
    5. Detects workflow state
    6. Runs sanity checks for red flag detection
    """
    # Initialize events list if not present
    if "events" not in state:
        state = {**state, "events": []}

    # Emit CYCLE_START event
    cycle_number = state.get("cycle_number", 1)
    state = _emit(state, EventType.CYCLE_START, cycle_number=cycle_number)

    # ── Contract: normalize session_info & check protocol version ──────
    # Fills in safe defaults for fields old clients don't send, then
    # checks whether the client version is still supported.
    session_info = state.get("session_info", {})
    try:
        from agent.contract import (
            normalize_session_info, check_client_version,
            get_deprecation_warnings,
        )
        session_info = normalize_session_info(session_info)
        state = {**state, "session_info": session_info}

        # Hard rejection: client too old
        rejection = check_client_version(session_info)
        if rejection:
            stop_reason, message, next_move = rejection
            state = _log(state, "PERCEIVE: Client version rejected — %s" % message)
            return {
                **state,
                "stop": True,
                "stop_reason": stop_reason,
                "abort_message": message,
                "next_move": next_move,
                "intent": {
                    "program": "STOP",
                    "stop": True,
                    "stop_reason": stop_reason,
                    "reasoning": message,
                    "files": {},
                    "strategy": {},
                },
            }

        # Soft warnings: deprecation notices
        warnings = get_deprecation_warnings(session_info)
        if warnings:
            state = {**state, "warnings": state.get("warnings", []) + warnings}
            state = _log(state, "PERCEIVE: Added %d deprecation warning(s)" % len(warnings))
    except ImportError:
        # contract.py not available (shouldn't happen, but safe fallback)
        pass

    # ── MR routing: an MR after_program names the routed MR program ──────
    # "stop after molecular replacement" is extracted as phenix.phaser;
    # when this client runs picard instead, the directive must name picard
    # or it is never satisfied.  See agent/mr_routing.py.
    #
    # 1. For a client that declares the capability, an MR that already
    #    succeeded satisfies a stop after either MR program, whichever
    #    ran (a session resumed with other routing, or with the routing
    #    off or failing): read from the history, with no routing call.
    _met = False
    try:
        _dirs = state.get("directives") or {}
        _sc = _dirs.get("stop_conditions") if isinstance(_dirs, dict) else None
        _ap = _sc.get("after_program") if isinstance(_sc, dict) else None
        _mr_set = ("phenix.phaser", "phenix.voyager.picard")
        if _ap in _mr_set and _mr_routing().client_supports_picard(
                _mr_routing_info(state)):
            try:
                from libtbx.langchain.agent.workflow_state import \
                    _analyze_history
            except ImportError:
                from agent.workflow_state import _analyze_history
            _h = _analyze_history(state.get("history") or [])
            _ran = [p for p, f in (("phenix.voyager.picard", "picard_done"),
                                   ("phenix.phaser", "phaser_done"))
                    if _h.get(f)]
            if _ran:
                _met = True
                if _ap not in _ran:
                    _dirs = dict(_dirs)
                    _dirs["stop_conditions"] = dict(_sc,
                                                    after_program=_ran[0])
                    state = {**state, "directives": _dirs}
                    state = _log(state, "PERCEIVE: after_program: %s -> %s "
                                 "(MR already done by %s)" % (
                                     _ap, _ran[0], _ran[0]))
    except Exception as _mr_e:
        state = _log(state, "PERCEIVE: MR-done check of after_program "
                     "skipped (%s)" % _mr_e)
    # 2. For a client that cannot run picard (or with the routing off),
    #    directives naming picard are taken out, as validate_directives
    #    dropped an unknown program before picard; a stop met in step 1
    #    is kept.
    try:
        if not _mr_routing().picard_eligible(_mr_routing_info(state)):
            _dirs = state.get("directives")
            _kept_sc = None
            if _met:
                _kept_sc = dict(_dirs["stop_conditions"])
                _dirs = dict(_dirs, stop_conditions={
                    k: v for k, v in _kept_sc.items()
                    if k != "after_program"})
            _stripped, _gone = _mr_routing().directives_without_picard(_dirs)
            if _met:
                _stripped = dict(_stripped or {})
                _stripped["stop_conditions"] = dict(
                    _stripped.get("stop_conditions") or {},
                    after_program=_kept_sc["after_program"])
            if _gone:
                state = {**state, "directives": _stripped}
                state = _log(state, "PERCEIVE: MR routing: %s taken out "
                             "of the directives (%s)" % (
                                 _mr_routing().PICARD, ", ".join(_gone)))
    except Exception as _mr_e:
        state = _log(state, "PERCEIVE: MR routing of directives "
                     "skipped (%s)" % _mr_e)
    # 3. Otherwise, for a client that can run picard, a stop after an MR
    #    program names the routed one.
    try:
        _dirs = state.get("directives") or {}
        _sc = _dirs.get("stop_conditions") if isinstance(_dirs, dict) else None
        _ap = _sc.get("after_program") if isinstance(_sc, dict) else None
        if _ap and not _met and _mr_routing().picard_eligible(
                _mr_routing_info(state)):
            _new_ap, _note = _mr_routing().gate_program(
                _ap, _mr_routing_info(state))
            if _note:
                _dirs = dict(_dirs)
                _dirs["stop_conditions"] = dict(_sc, after_program=_new_ap)
                state = {**state, "directives": _dirs}
                state = _log(state, "PERCEIVE: after_program: " + _note)
    except Exception as _mr_e:
        state = _log(state, "PERCEIVE: MR routing of after_program "
                     "skipped (%s)" % _mr_e)

    log_text = state.get("log_text", "")
    history = state.get("history", [])

    # 1. Derive metrics from history
    metrics_history = derive_metrics_from_history(history)

    # 2. Extract metrics from current log
    #
    # The dispatching client knows which program produced log_text and
    # sends it as session_info["log_program"] (contract v9).  Use it.
    # Content matching is wrong on 10 of 19 real logs, and the label is
    # not cosmetic: analyze_metrics_trend gates its success stop on
    #     any(m["program"] in ("phenix.molprobity", "phenix.model_vs_data"))
    # so a mislabelled cycle can satisfy the guard that exists to prevent
    # declaring success before validation has run.  Observed: a
    # phenix.refine log labelled phenix.molprobity.
    #
    # None when the client is older, or cannot confirm the program; then
    # extract_all_metrics infers as before.
    _log_program = session_info.get("log_program")
    try:
        from phenix.phenix_ai.log_parsers import extract_all_metrics
        if _log_program:
            analysis = extract_all_metrics(log_text, program=_log_program)
        else:
            analysis = extract_all_metrics(log_text)
    except ImportError:
        # Fallback if log_parsers not available
        analysis = _fallback_extract_metrics(log_text)

    # The client's program is authoritative for the label.
    #
    # extract_all_metrics already sets metrics["program"] = program when
    # the argument is supplied, so this is a no-op on that path.  It
    # matters for _fallback_extract_metrics below, which ignores the
    # argument entirely and labels from its own detection -- and that
    # name would otherwise reach metrics_history and the validation
    # gate.
    if _log_program and isinstance(analysis, dict):
        _detected = analysis.get("program")
        if _detected and _detected != _log_program:
            _msg = ("cycle %s: log identified as %s by content matching, "
                    "but the client ran %s -- using the client's program"
                    % (state.get("cycle_number"), _detected, _log_program))
            state = _log(state, "PERCEIVE: %s" % _msg)
            # debug_log is not echoed at normal verbosity and is not
            # persisted in agent_session.json, so an override would leave
            # no trace an operator can see.  warnings IS surfaced by the
            # client (ai_agent.py prints it via vlog.quiet) and travels
            # the same response path for local and remote alike.
            #
            # One line per affected cycle, not per run: server state is
            # rebuilt from the request each cycle, so there is nowhere to
            # accumulate a per-run total.
            state = {**state,
                     "warnings": list(state.get("warnings", []))
                                 + ["[IDENTITY] %s" % _msg]}
        analysis["program"] = _log_program

    # 2b. CRITICAL: Ensure we have the LAST r_free/r_work values
    # Refinement logs contain multiple R-free values (one per macro cycle).
    # Some extractors return the FIRST match, but we need the FINAL value.
    # Always re-extract using our robust last-match method to be safe.
    if log_text:
        # Use the shared r_factors helper, NOT patterns.extract_last_float.
        #
        # The generic pattern locates the LABEL and takes the first
        # number after it.  In every paired form Phenix emits --
        # R/Rfree=0.21/0.27, R and R-free: 0.20 0.26, R/R-free: 0.5/0.54
        # -- that number is the R-WORK column.  The value drove stop
        # decisions: at 2.5 A the success threshold is 0.23, so a
        # misread 0.21 stopped a run that a correct 0.27 would have
        # continued.  Seen in production as "R-free: 0.2000 (was
        # 0.2617)".  It also passed 999.90 through as an R-free.
        from libtbx.langchain.agent.r_factors import (
            extract_last_r_factors, r_factors_are_consistent)
        last_r_free, last_r_work = extract_last_r_factors(log_text)

        if last_r_free is not None:
            # Only override if we found a value and it differs
            # (the last value should be <= first value after refinement converges)
            if analysis is None:
                analysis = {}
            analysis["r_free"] = last_r_free

        # R-free is computed on reflections held out of refinement, so it
        # cannot be below R-work.  An inversion means a column was
        # misread.  Report it rather than acting on it silently; the
        # tolerance allows for two legitimately close values rounded
        # differently (a run recorded 0.21 against 0.2107).
        if not r_factors_are_consistent(last_r_free, last_r_work):
            state = _log(state,
                "PERCEIVE: WARNING r_free (%s) is below r_work (%s) -- at "
                "least one was read from the wrong column; not using them"
                % (last_r_free, last_r_work))
            last_r_free = None
            last_r_work = None

        if last_r_work is not None:
            if analysis is None:
                analysis = {}
            analysis["r_work"] = last_r_work

    # 3. Append current cycle metrics if we have useful data
    if analysis and any(v is not None for k, v in analysis.items() if k != "program"):
        current_metrics = {
            "cycle": len(metrics_history) + 1,
            "program": analysis.get("program", "unknown"),
            "r_free": analysis.get("r_free"),
            "r_work": analysis.get("r_work"),
            "tfz": analysis.get("tfz"),
            "llg": analysis.get("llg"),
            "resolution": analysis.get("resolution"),
            "map_cc": analysis.get("map_cc"),
        }
        metrics_history.append(current_metrics)

    # 4. Analyze metrics trend
    # Resolve the data resolution through the shared resolver (see
    # resolve_session_resolution / ARCHITECTURE section 48), so perceive() and
    # build() agree on the same value.  Prefers the authoritative
    # session_resolution; falls back through workflow_state, log_analysis, the
    # most recent per-cycle metric resolution, and finally a history command.
    # Getting this wrong made the stop evaluator use the resolution-INDEPENDENT
    # R-free target (0.28) instead of the banded target -- a premature
    # "TARGET REACHED" at sub-2A (see section 47).
    resolution, _resolution_source = resolve_session_resolution(
        state, metrics_history=metrics_history)

    # Get available_files first (needed for both experiment type detection and workflow state)
    available_files = state.get("available_files", [])

    # Supplement: inject output files from history entries.
    # Some clients only send original user files in available_files but track
    # program outputs in the history's output_files lists.  Without this,
    # downstream programs (e.g. ligandfit needing map_coeffs_mtz from refine)
    # cannot find the files they need.
    history = state.get("history", [])
    # Base names that more than one file of the session has, taken before
    # files are left out below (an output with a name already seen, a
    # file in a temporary folder): the client's entries under a base
    # name are for one file of that name, which may be one that is left
    # out (_rfree_map_for_builder).
    files_and_outputs = list(available_files or [])
    for entry in history or []:
        if isinstance(entry, dict):
            files_and_outputs.extend(entry.get("output_files") or [])
    state = {**state, "names_of_several_files": _names_of_several_files(
        files_and_outputs)}
    if history:
        seen_basenames = {os.path.basename(f) for f in available_files if f}
        history_additions = []
        for hist_entry in history:
            if isinstance(hist_entry, dict):
                for f in hist_entry.get("output_files", []):
                    if f:
                        bn = os.path.basename(f)
                        if bn not in seen_basenames:
                            history_additions.append(f)
                            seen_basenames.add(bn)
        if history_additions:
            available_files = list(available_files) + history_additions
            state = _log(state, "PERCEIVE: Injected %d output file(s) from history: %s" % (
                len(history_additions),
                ", ".join(os.path.basename(f) for f in history_additions)))

    # Detect whether files are on the local filesystem.
    # On a remote server, client file paths don't exist locally — all disk I/O
    # (os.path.exists, glob, open) would fail silently.  Skip it entirely.
    files_local = _files_are_local(available_files)
    if not files_local:
        state = _log(state,
          "PERCEIVE: Files not on local disk "
          "(server mode) — skipping disk I/O")

    # NOTE: Companion file discovery (scanning directories of known files
    # to find related outputs like map coefficients MTZ from refine) is
    # handled on the CLIENT side by session.get_available_files(), which
    # calls _find_missing_outputs() and scans agent sub-directories.
    # We deliberately do NOT scan directories here in the graph because
    # it can pick up unintended files from user input directories.

    # Filter out intermediate/temporary files (e.g., TEMP0/ from
    # ligandfit)
    pre_filter_count = len(available_files)
    available_files = _filter_intermediate_files(available_files)
    if len(available_files) < pre_filter_count:
        removed_count = pre_filter_count - len(available_files)
        state = _log(state,
          "PERCEIVE: Filtered %d intermediate/temp "
          "file(s)" % removed_count)

    # CRITICAL: Store updated file list back in state so downstream nodes
    # (build, validate) see the discovered/filtered files too.
    if available_files is not state.get("available_files"):
        state = {**state, "available_files": available_files}

    # Disk-access flag for build and fallback: False only when none of
    # the files they may read is on this machine.  (The sample above can
    # miss files that are here; build must still check those.)
    state = {**state, "files_local": files_local or _files_are_local(
        _files_build_may_read(available_files, state.get("session_info")),
        sample_size=None)}

    # Detect experiment type for proper trend analysis
    # PRIORITY: Use session's locked experiment_type first, then detect from files
    session_info = state.get("session_info", {})
    session_experiment_type = session_info.get("experiment_type", "")

    if session_experiment_type:
        # Use session's locked experiment type (already validated)
        experiment_type = session_experiment_type
        if experiment_type == "cryoEM":  # Normalize case
            experiment_type = "cryoem"
    else:
        # Fall back to file-based detection
        # DEFENSIVE: Flatten and filter available_files — clients occasionally send
        # nested lists (e.g. half-map pairs as [map1, map2] instead of two strings).
        available_files_clean = []
        for f in available_files:
            if isinstance(f, list):
                available_files_clean.extend(x for x in f if x and isinstance(x, str))
            elif f is not None and isinstance(f, str):
                available_files_clean.append(f)
        if len(available_files_clean) != len(available_files):
            state = _log(state, "PERCEIVE: WARNING - Normalized available_files: %d -> %d entries (flattened lists / removed None)" %
                        (len(available_files), len(available_files_clean)))
            available_files = available_files_clean
            state = {**state, "available_files": available_files}
        has_map = any(f.lower().endswith(('.mrc', '.ccp4', '.map')) for f in available_files)
        has_mtz = any(f.lower().endswith(('.mtz', '.sca', '.hkl')) for f in available_files)
        experiment_type = "cryoem" if has_map and not has_mtz else "xray"

    # Check for YAML mode (from state or global setting)
    use_yaml = state.get("use_yaml_mode", USE_YAML_METRICS)

    metrics_trend = analyze_metrics_trend(
        metrics_history, resolution, experiment_type,
        use_yaml_evaluator=use_yaml
    )

    # 5. Detect workflow state
    use_yaml_workflow = state.get("use_yaml_mode", USE_YAML_WORKFLOW)

    # Debug: check history for mtriage
    mtriage_in_history = any(
        "mtriage" in (h.get("program", "") + h.get("command", "")).lower()
        for h in history if isinstance(h, dict)
    )
    state = _log(state, "PERCEIVE: History has %d entries, mtriage_in_history=%s" % (
        len(history), mtriage_in_history))
    # Extra diagnostic when mtriage expected but not found
    if not mtriage_in_history and len(history) > 0:
        for i, h in enumerate(history):
            if isinstance(h, dict):
                prog = h.get("program", "<empty>")
                cmd_preview = (h.get("command", "") or "")[:60]
                result_preview = (h.get("result", "") or "")[:40]
                state = _log(state,
                    "PERCEIVE: History[%d]: program=%r, cmd=%r, result=%r" % (
                        i, prog, cmd_preview, result_preview))
            else:
                state = _log(state,
                    "PERCEIVE: History[%d]: type=%s (not a dict)" % (
                        i, type(h).__name__))

    workflow_state = detect_workflow_state(
        history=history,
        available_files=available_files,
        analysis=analysis,
        maximum_automation=state.get("maximum_automation", True),
        use_yaml_engine=use_yaml_workflow,
        directives=state.get("directives", {}),
        session_info={
            **state.get("session_info", {}),
            "user_advice": state.get("user_advice", ""),
            # P4 fix: mirror session_blocked_programs into session_info so
            # get_workflow_state can read it via session_info.get(...).
            # The top-level state is initialized correctly from create_initial_state
            # each cycle; this bridge ensures mid-cycle PLAN updates (new blocks
            # added this cycle) are also visible to PERCEIVE within the same graph
            # invocation when get_valid_programs is called.
            "session_blocked_programs": state.get(
                "session_blocked_programs", []),
        },
        files_local=files_local,
    )

    # v116.16 DIAG: dump workflow_state right after detect_workflow_state
    # returns, BEFORE any PERCEIVE post-processing.  Gated on env var so
    # it's a no-op for normal runs.  Enabled with PHENIX_AGENT_DIAG_PLAN=1.
    if os.environ.get("PHENIX_AGENT_DIAG_PLAN"):
        import json as _diag_json
        print("=" * 70)
        print("[DIAG_PLAN] AFTER detect_workflow_state (PERCEIVE node)")
        print("=" * 70)
        print("[DIAG_PLAN]   state         = %r"
              % workflow_state.get("state"))
        print("[DIAG_PLAN]   step_info     = %r"
              % workflow_state.get("step_info"))
        print("[DIAG_PLAN]   valid_programs= %r"
              % workflow_state.get("valid_programs"))
        print("[DIAG_PLAN]   reason        = %r"
              % (workflow_state.get("reason") or "")[:200])
        try:
            print("[DIAG_PLAN]   directives    = %s"
                  % _diag_json.dumps(state.get("directives", {}), indent=2))
        except Exception:
            print("[DIAG_PLAN]   directives    = %r"
                  % state.get("directives", {}))
        _si = state.get("session_info", {}) or {}
        print("[DIAG_PLAN]   plan_has_pending_stages   = %r"
              % _si.get("plan_has_pending_stages", False))
        print("[DIAG_PLAN]   plan_next_stage_programs  = %r"
              % _si.get("plan_next_stage_programs", None))
        print("[DIAG_PLAN]   advice_changed            = %r"
              % _si.get("advice_changed", False))
        print("=" * 70, flush=True)

    # Q1: When the user provides new advice on resume and the workflow is
    # already in the 'complete' phase, the valid_programs list is just
    # ["STOP"], which means the LLM never gets to act on the new advice.
    # Step back to 'validate' phase instead — it contains polder,
    # molprobity, model_vs_data, and refine, giving the LLM the right
    # menu to respond to follow-up instructions.
    session_info = state.get("session_info", {})
    # Q1 step-back: fire ONLY on advice_changed (new/different advice this resume).
    # Previously this also triggered on any non-empty user_advice, causing the
    # step-back to repeat every cycle when README/instructions were present and
    # preventing the workflow from ever completing normally.  Fix: only step back
    # when advice_changed is True (set once on resume, cleared by ai_agent.py
    # after the first successful post-resume cycle).
    if (workflow_state.get("step_info", {}).get("step") == "complete" and
            session_info.get("advice_changed", False)):
        try:
            from libtbx.langchain.agent.workflow_engine import WorkflowEngine as _WE
            _eng = _WE()
            _validate_step = {"step": "validate"}
            _ctx = workflow_state.get("context", {})
            _exp = workflow_state.get("experiment_type", "xray")
            _dir = state.get("directives", {})
            _new_valid = _eng.get_valid_programs(_exp, _validate_step, _ctx, _dir)
            workflow_state = dict(workflow_state)
            workflow_state["valid_programs"] = _new_valid
            workflow_state["step_info"] = {
                "step": "validate",
                "reason": "advice_changed: stepped back from complete step",
            }
            state = _log(state,
                "PERCEIVE: advice_changed — stepped back from 'complete' to 'validate' "
                "step. valid_programs: %s" % _new_valid)
        except Exception as _qe:
            state = _log(state,
                "PERCEIVE: complete-step step-back failed (%s) — "
                "valid_programs unchanged" % _qe)

    # If user explicitly requested a program, inject it into valid_programs
    # regardless of workflow step (the user knows what they want)
    # BUT: Don't inject if a forced_program is set from directives — the
    # directive system (after_program) understands multi-step ordering while
    # explicit_program is a simple text scan that would conflict.
    # v115.09b: Also don't inject if the program's done flag is already set.
    # The LLM may re-request a completed program (e.g. resolve_cryo_em after
    # it succeeded) — the done flag prevents useless re-runs that cause loops.
    # Legitimate re-runs with different parameters go through prefer_programs
    # or after_program directives, which use a different path.
    explicit_prog = session_info.get("explicit_program")
    forced_prog = workflow_state.get("forced_program")
    if explicit_prog and not forced_prog:
        # Check if the program is already done
        _already_done = False
        _done_flag_name = None
        try:
            from libtbx.langchain.knowledge.program_registration import (
                get_program_done_flag_map)
            _flag_map = get_program_done_flag_map()
            _done_flag_name = _flag_map.get(explicit_prog)
        except ImportError:
            try:
                from knowledge.program_registration import (
                    get_program_done_flag_map)
                _flag_map = get_program_done_flag_map()
                _done_flag_name = _flag_map.get(explicit_prog)
            except ImportError:
                pass
        if _done_flag_name:
            _ctx = workflow_state.get("context", {})
            _already_done = bool(_ctx.get(_done_flag_name))

        if _already_done:
            state = _log(state,
                "PERCEIVE: Skipped explicit_program %s "
                "(already done: %s=True)" % (
                    explicit_prog, _done_flag_name))
        else:
            valid_progs = workflow_state.get("valid_programs", [])
            if explicit_prog not in valid_progs:
                valid_progs.append(explicit_prog)
                workflow_state["valid_programs"] = valid_progs
                state = _log(state,
                    "PERCEIVE: Injected explicit program "
                    "request: %s" % explicit_prog)
    elif explicit_prog and forced_prog and explicit_prog != forced_prog:
        state = _log(state, "PERCEIVE: Skipped explicit_program %s (forced_program %s takes precedence)" % (
            explicit_prog, forced_prog))

    # v115.05: Inject plan-stage programs when the plan has
    # pending stages but the workflow engine only offers STOP.
    # This happens when the plan calls for polder or ligandfit
    # after refine — the xray_refined step doesn't include
    # these programs, so the workflow engine returns [STOP].
    # The plan knows better: it was generated from the user's
    # README/advice and has the full pipeline.
    if session_info.get("plan_has_pending_stages", False):
        _valid = workflow_state.get("valid_programs", [])
        _non_stop = [p for p in _valid if p != "STOP"]
        if not _non_stop:
            _plan_progs = session_info.get(
                "plan_next_stage_programs", [])
            if _plan_progs:
                for p in _plan_progs:
                    if p not in _valid:
                        _valid.append(p)
                workflow_state["valid_programs"] = _valid
                state = _log(state,
                    "PERCEIVE: Injected plan-stage programs "
                    "(plan has pending stages): %s"
                    % _plan_progs)

    # Option 2a: offer the current ACTIVE stage's un-run lead program (e.g.
    # phenix.autobuild) even when the workflow engine ALSO offers other non-STOP
    # programs.  Without this, after a reactive deviation holds model_rebuilding
    # active, the engine keeps offering only its default next program (e.g.
    # molprobity) and the rebuild's lead program is never presented — so the
    # agent never runs it.  Unlike the STOP-only injection above, this fires
    # regardless of what else is valid, because the plan explicitly wants this
    # program run now.
    _lead = session_info.get("plan_current_unrun_lead_program", "")
    if _lead:
        _valid = workflow_state.get("valid_programs", [])
        if _lead not in _valid:
            _valid.append(_lead)
            workflow_state["valid_programs"] = _valid
            state = _log(state,
                "PERCEIVE: Injected plan lead program %s "
                "(current stage active and un-run)" % _lead)

    # J5: Log zombie state corrections so users know why a previously-run
    # program is being offered again (helps debug crash/restart scenarios).
    for diag in workflow_state.get("zombie_diagnostics", []):
        state = _log(state, "PERCEIVE: ZOMBIE STATE — " + diag)

    # S2c: Log when unclassified PDB files were promoted to search_model so
    # that the placement detection → docking routing is visible in debug output.
    if workflow_state.get("context", {}).get("unclassified_promoted_to_search_model"):
        _promoted = workflow_state.get("categorized_files", {}).get("unclassified_pdb", [])
        state = _log(state,
            "PERCEIVE: S2c: Promoted %d unclassified PDB(s) to search_model for docking: %s"
            % (len(_promoted), [os.path.basename(f) for f in _promoted]))

    # Debug categorization (helps diagnose model vs search_model issues)
    categorized = workflow_state.get("categorized_files", {})
    model_files = categorized.get("model", [])
    search_model_files = categorized.get("search_model", [])
    if search_model_files and not model_files:
        state = _log(state, "PERCEIVE: Has search_model but no model - sanity check may trigger")
        for f in search_model_files[:3]:
            state = _log(state, "PERCEIVE:   search_model: %s" % os.path.basename(f))

    # Debug MTZ categorization (helps diagnose map_coeffs_mtz missing issues)
    # This recurring bug causes ligandfit to fail after refinement.
    mtz_categories = ["data_mtz", "map_coeffs_mtz", "refine_map_coeffs",
                      "denmod_map_coeffs", "predict_build_map_coeffs"]
    mtz_summary = []
    for cat in mtz_categories:
        cat_files = categorized.get(cat, [])
        if cat_files:
            mtz_summary.append("%s=[%s]" % (cat,
                ", ".join(os.path.basename(f) for f in cat_files)))
    if mtz_summary:
        state = _log(state, "PERCEIVE: MTZ categories: %s" % "; ".join(mtz_summary))
    # Warn if we have MTZ files but no map_coeffs after refinement
    has_refine_history = any(
        isinstance(h, dict) and "refine" in (h.get("program") or "").lower()
        for h in history
    )
    if has_refine_history and not categorized.get("map_coeffs_mtz"):
        state = _log(state, "PERCEIVE: WARNING: Refinement in history but no map_coeffs_mtz! "
                     "data_mtz=%s" % [os.path.basename(f)
                                      for f in categorized.get("data_mtz", [])])

    # Surface ignored-but-recognized file formats as WARNING events
    # so the LLM and user are aware.  Message is deliberately
    # non-actionable to prevent hallucinated recovery attempts.
    for _ig in categorized.get("ignored_formats", []):
        state = _emit(state, EventType.WARNING,
            message="%s: %s" % (_ig.get("file", "?"),
                                _ig.get("note", "unrecognized format")))

    # v115.09b: Removed proactive .sca-only detection (was v115.09 Fix 2).
    # Replaced by reactive detection: xtriage's "No unit cell info available"
    # error is now in diagnosable_errors.yaml as missing_crystal_symmetry.
    # The DiagnosisDetector fires on the failed result and stops with a
    # helpful diagnosis.  The proactive check couldn't distinguish
    # p9-xtriage (needs cell) from gene-5-mad (works fine) because both
    # have .sca + sequence files.

    # Override detected experiment_type with locked session experiment_type if available
    session_info = state.get("session_info", {})
    session_experiment_type = session_info.get("experiment_type", "")
    if session_experiment_type:
        state = _log(state, "PERCEIVE: Using locked experiment_type from session: %s (detected was: %s)" % (
            session_experiment_type, workflow_state.get("experiment_type")))
        workflow_state["experiment_type"] = session_experiment_type

    # === EMIT STATE_DETECTED EVENT ===
    state = _emit(state, EventType.STATE_DETECTED,
        workflow_state=workflow_state.get("state", "unknown"),
        experiment_type=workflow_state.get("experiment_type", experiment_type),
        reason=workflow_state.get("reason", ""),
        valid_programs=workflow_state.get("valid_programs", []))

    # === EMIT METRICS_EXTRACTED EVENT ===
    # Get previous metrics for comparison
    prev_metrics = metrics_history[-2] if len(metrics_history) >= 2 else None
    metrics_event_data = {}
    if analysis:
        for key in ["r_free", "r_work", "resolution", "map_cc", "tfz", "llg", "clashscore"]:
            val = analysis.get(key)
            if val is not None:
                # Coerce to float — event_formatter does arithmetic
                # (e.g. r_free - r_free_prev) and crashes on strings.
                try:
                    val = float(val)
                except (ValueError, TypeError):
                    continue
                metrics_event_data[key] = val
                # Add previous value if available
                if prev_metrics and prev_metrics.get(key) is not None:
                    try:
                        metrics_event_data[key + "_prev"] = float(
                            prev_metrics[key])
                    except (ValueError, TypeError):
                        pass
    if metrics_event_data:
        state = _emit(state, EventType.METRICS_EXTRACTED, **metrics_event_data)

    # Log the results
    if analysis:
        metrics_str = ", ".join([
            "%s=%s" % (k, v) for k, v in sorted(analysis.items())
            if k != "program" and v is not None
        ])
        state = _log(state, "PERCEIVE: Extracted metrics: %s" % metrics_str)
    else:
        state = _log(state, "PERCEIVE: No metrics extracted")

    state = _log(state, "PERCEIVE: Workflow state: %s" % workflow_state["state"])

    # Log valid_programs for debugging
    valid_progs = workflow_state.get("valid_programs", [])
    state = _log(state, "PERCEIVE: Valid programs: %s" % ", ".join(valid_progs))

    # ── B9: Loop / stuck detection ────────────────────────────────────────────
    # B9a: If the set of non-STOP valid_programs is identical for N consecutive
    #      PERCEIVE cycles, the workflow is stuck.  Halt with a rich diagnostic
    #      so the user (or developer) understands WHY nothing can advance.
    # B9b: Dead-end check — flag any program whose done-flag is already True
    #      (indicates a mismatch between condition logic and done_tracking).
    #
    # We compare *sorted* program lists so that ordering changes don't reset
    # the counter, and we exclude STOP because a stuck-with-STOP state is
    # already handled by the directive system.
    _STUCK_THRESHOLD = 3  # consecutive identical cycles before halting

    actionable_progs = sorted(p for p in valid_progs if p != "STOP")
    prev_actionable  = sorted(
        p for p in state.get("_prev_valid_programs", []) if p != "STOP"
    )
    if actionable_progs and actionable_progs == prev_actionable:
        stuck_count = state.get("_stuck_count", 0) + 1
    else:
        stuck_count = 0  # reset on any change

    state = {**state,
             "_prev_valid_programs": list(valid_progs),
             "_stuck_count": stuck_count}

    # B9b: Dead-end detection
    context_for_loop = workflow_state.get("context", {})
    for prog in actionable_progs:
        # Build the canonical done-flag for this program
        short = prog.replace("phenix.", "").replace(".", "_")
        done_key = short + "_done"
        if context_for_loop.get(done_key):
            state = _log(state,
                "PERCEIVE: LOOP WARNING — %s is in valid_programs but %s=True. "
                "Condition logic and done_tracking may be inconsistent." % (prog, done_key))

    # B9c: Halt with diagnostic if stuck too long
    if stuck_count >= _STUCK_THRESHOLD and actionable_progs:
        diag_lines = [
            "PERCEIVE: STUCK LOOP DETECTED — valid_programs has been %r for %d "
            "consecutive cycles. Stopping to prevent infinite loop." % (
                actionable_progs, stuck_count),
            "PERCEIVE: STUCK DIAGNOSTIC — workflow step: %s" % (
                workflow_state.get("state", "unknown")),
            "PERCEIVE: STUCK DIAGNOSTIC — step reason: %s" % (
                workflow_state.get("reason", "unknown")),
        ]
        # Log why each candidate program is blocked
        try:
            engine = workflow_state.get("_engine")  # injected by detect_workflow_state if available
            exp_type = workflow_state.get("experiment_type", "unknown")
            for prog in actionable_progs:
                if engine:
                    reason = engine.explain_unavailable_program(exp_type, prog, context_for_loop)
                    if reason:
                        diag_lines.append("PERCEIVE: STUCK DIAGNOSTIC — %s blocked: %s" % (prog, reason))
        except Exception:
            pass
        # Key context flags for the diagnostic
        key_flags = [k for k in sorted(context_for_loop.keys())
                     if k.endswith("_done") or k.startswith("has_")]
        flag_vals = {k: context_for_loop[k] for k in key_flags if context_for_loop.get(k)}
        diag_lines.append("PERCEIVE: STUCK DIAGNOSTIC — truthy context flags: %s" % flag_vals)

        for line in diag_lines:
            state = _log(state, line)

        return {
            **state,
            "log_analysis": analysis or {},
            "metrics_history": metrics_history,
            "metrics_trend": metrics_trend,
            "workflow_state": workflow_state,
            "command": "STOP",
            "stop": True,
            "stop_reason": "stuck_loop",
            "abort_message": (
                "Workflow is stuck: valid_programs=%r has not changed for %d cycles.\n"
                "Phase: %s\nReason: %s\n\n"
                "This usually means a done flag, file category, or condition is "
                "preventing the workflow from advancing. Check the PERCEIVE log above "
                "for 'STUCK DIAGNOSTIC' entries." % (
                    actionable_progs, stuck_count,
                    workflow_state.get("state", "unknown"),
                    workflow_state.get("reason", "unknown"))
            ),
        }
    # ── end B9 ───────────────────────────────────────────────────────────────

    # Log why common programs are NOT available (helps diagnose issues)
    unavailable = workflow_state.get("unavailable_explanations", {})
    if unavailable:
        for prog, reason in unavailable.items():
            state = _log(state, "PERCEIVE: %s unavailable: %s" % (prog, reason))

    # Log forced_program if set
    forced_prog = workflow_state.get("forced_program")
    if forced_prog:
        state = _log(state, "PERCEIVE: Forced program (after_program directive): %s" % forced_prog)

    # Log file categorization for debugging
    categorized = workflow_state.get("categorized_files", {})
    if categorized:
        cat_summary = ", ".join([
            "%s=%d" % (k, len(v) if isinstance(v, list) else 1)
            for k, v in categorized.items() if v
        ])
        state = _log(state, "PERCEIVE: Categorized files: %s" % cat_summary)
    state = _log(state, "PERCEIVE: Available files count: %d" % len(available_files))

    # Log key context values for debugging ligandfit availability
    context = workflow_state.get("context", {})
    refine_count = context.get("refine_count", 0)
    r_free = context.get("r_free")
    has_ligand = context.get("has_ligand_file", False)
    state = _log(state, "PERCEIVE: Context: refine_count=%d, r_free=%s, has_ligand_file=%s" % (
        refine_count, r_free, has_ligand))

    # Note: user_wants_ligandfit is set in context for routing decisions,
    # but we do NOT block ligandfit based on the absence of a separate ligand
    # coordinate file — phenix.ligandfit can work with just a residue code
    # (e.g. ligand_type=ATP) or with a ligand PDB supplied by the user.
    _wants_ligfit = context.get("user_wants_ligandfit", False)
    if _wants_ligfit:
        state = _log(state, "PERCEIVE: user_wants_ligandfit=True, has_ligand_file=%s" % has_ligand)

    # Log metrics trend details for debugging
    consecutive_rsr = metrics_trend.get("consecutive_rsr", 0)
    consecutive_refines = metrics_trend.get("consecutive_refines", 0)
    # The cap that actually stops a repeated program is
    # check_consecutive_program_cap (below, ~line 1461), which fires at 3
    # for ANY program.  metrics_analyzer's EXCESSIVE_REFINEMENT rule at 5
    # is shadowed by it and never fires, so "stop at 5" misinformed
    # anyone reading the log.
    if consecutive_rsr > 0:
        state = _log(state, "PERCEIVE: Consecutive RSR cycles: %d (cap 3)"
                     % consecutive_rsr)
    if consecutive_refines > 0:
        state = _log(state, "PERCEIVE: Consecutive refine cycles: %d (cap 3)"
                     % consecutive_refines)

    trend_summary = metrics_trend.get("trend_summary", "")
    if trend_summary:
        state = _log(state, "PERCEIVE: Metrics trend: %s" % trend_summary)

    if metrics_trend.get("should_stop"):
        state = _log(state, "PERCEIVE: Auto-stop recommended: %s" % metrics_trend["reason"])

    # === EMIT METRICS_TREND EVENT ===
    state = _emit(state, EventType.METRICS_TREND,
        improving=metrics_trend.get("improving", False),
        plateau=metrics_trend.get("plateau_detected", metrics_trend.get("should_stop", False)),
        cycles_analyzed=len(metrics_history),
        trend_summary=trend_summary,
        should_stop=metrics_trend.get("should_stop", False),
        stop_reason=metrics_trend.get("reason", ""))

    # 6. Run sanity checks for red flag detection
    session_info = state.get("session_info", {})
    abort_on_red_flags = state.get("abort_on_red_flags", True)
    abort_on_warnings = state.get("abort_on_warnings", False)

    # Use session_info experiment_type (locked) first, then workflow_state, then detected
    session_experiment_type = session_info.get("experiment_type", "")
    effective_experiment_type = (
        session_experiment_type or
        workflow_state.get("experiment_type") or
        experiment_type
    )

    # Log best_files status and validate against available files
    best_files = session_info.get("best_files", {})
    if best_files:
        best_files_summary = ", ".join([
            "%s=%s" % (k, os.path.basename(v[0] if isinstance(v, list) else v))
            for k, v in best_files.items() if v
        ])
        state = _log(state, "PERCEIVE: Best files: %s" % best_files_summary)

    # VALIDATION: Check if best_files seem stale compared to available files
    # If we have a refined model in available_files but best_files shows phaser output,
    # we need to recalculate best_files on-the-fly
    if best_files:
        current_best_model = best_files.get("model")
        if current_best_model:
            current_best_basename = os.path.basename(current_best_model).lower()
            # Check if best model is a phaser/early-stage model
            # (not picard's: its model goes with the data picard wrote,
            # which a choice of the best files by name would not keep
            # together; the best files the session gives then stand)
            if 'phaser' in current_best_basename or 'mr_' in current_best_basename:
                # Check if we have refined models in available_files
                for f in available_files:
                    basename = os.path.basename(f).lower()
                    # If we find a refined model, best_files is stale
                    if 'refine' in basename and basename.endswith('.pdb'):
                        state = _log(state, "PERCEIVE: WARNING - best_files may be stale (has phaser but refined exists: %s)" % os.path.basename(f))
                        # Recalculate best_files on the fly
                        try:
                            from libtbx.langchain.agent.best_files_tracker import BestFilesTracker
                            temp_tracker = BestFilesTracker()
                            for avail_f in available_files:
                                temp_tracker.evaluate_file(avail_f, cycle=1, metrics=None, stage=None)
                            new_best = temp_tracker.get_best_dict()
                            if new_best.get("model") != current_best_model:
                                state = _log(state, "PERCEIVE: Recalculated best_files: model=%s" % os.path.basename(new_best.get("model", "none")))
                                # Update session_info with recalculated best_files
                                session_info["best_files"] = new_best
                                state = {**state, "session_info": session_info}
                        except Exception as e:
                            state = _log(state, "PERCEIVE: Could not recalculate best_files: %s" % str(e))
                        break

    # Build sanity check context
    categorized_files = workflow_state.get("categorized_files", {})
    session_resolution = state.get("session_resolution") or resolution
    sanity_context = {
        "experiment_type": effective_experiment_type,
        # SEMANTIC: 'model' = positioned models (phaser_output, refined, docked)
        # SEMANTIC: 'search_model' = templates NOT yet positioned (predicted, pdb_template)
        "has_model": bool(categorized_files.get("model")),
        "has_search_model": bool(categorized_files.get("search_model")),
        "has_data_mtz": bool(categorized_files.get("data_mtz")),
        "has_map_coeffs_mtz": bool(categorized_files.get("map_coeffs_mtz")),
        # Check all map categories for cryo-EM
        "has_map": bool(
            categorized_files.get("map") or
            categorized_files.get("full_map") or
            categorized_files.get("half_map")
        ),
        # Resolution is known if we have a value from mtriage/xtriage
        "has_resolution": session_resolution is not None,
        "state": workflow_state.get("state", ""),
        "history": history,
        "metrics_history": metrics_history,
        "resolution": session_resolution,
        "categorized_files": categorized_files,
    }

    # Debug: log key sanity context values
    state = _log(state, "PERCEIVE: Sanity context: exp_type=%s, session_exp_type=%s, has_data_mtz=%s, has_model=%s, has_search_model=%s, has_map=%s" % (
        sanity_context.get("experiment_type"),
        session_info.get("experiment_type", ""),
        sanity_context.get("has_data_mtz"),
        sanity_context.get("has_model"),
        sanity_context.get("has_search_model"),
        sanity_context.get("has_map"),
    ))

    # Run sanity checks
    try:
        from libtbx.langchain.agent.sanity_checker import SanityChecker
        checker = SanityChecker()
    except ImportError:
        checker = None

    if checker:
        sanity_result = checker.check(
            sanity_context,
            session_info,
            abort_on_red_flags=abort_on_red_flags,
            abort_on_warnings=abort_on_warnings
        )

        # === EMIT SANITY_CHECK EVENT ===
        # SanityChecker assigns severity "critical" or "warning" -- never
        # "red_flag".  Filtering on "red_flag" here made this list ALWAYS
        # empty, so the structured event reported no red flags on exactly
        # the runs that had them.  The abort itself was unaffected
        # (should_abort comes from the critical count) and abort_message
        # was correct, which is why nothing surfaced the mismatch.
        #
        # "red_flag" is the name this pipeline uses for a critical sanity
        # issue -- see abort_on_red_flags and stop_reason="red_flag" --
        # so the EVENT keeps that name and the SEVERITY it filters on is
        # corrected to the one the checker actually emits.
        red_flags = [i.message for i in sanity_result.issues
                     if i.severity == "critical"]
        warnings = [i.message for i in sanity_result.issues if i.severity == "warning"]
        state = _emit(state, EventType.SANITY_CHECK,
            passed=not sanity_result.should_abort,
            red_flags=red_flags,
            warnings=warnings)

        # Log any warnings
        for issue in sanity_result.issues:
            if issue.severity == "warning":
                state = _log(state, "PERCEIVE: SANITY WARNING [%s]: %s" % (issue.code, issue.message))

        # Handle abort
        if sanity_result.should_abort:
            # Log the specific issues
            for issue in sanity_result.issues:
                state = _log(state, "PERCEIVE: RED FLAG [%s]: %s" % (issue.code, issue.message))
            state = _log(state, "PERCEIVE: SANITY ABORT - Stopping due to red flag(s)")

            # Build detailed abort message with diagnostic info
            abort_msg = sanity_result.abort_message
            diag_info = []
            diag_info.append("Diagnostic info:")
            diag_info.append("  - Available files: %d" % len(state.get("available_files", [])))
            diag_info.append("  - has_data_mtz: %s" % sanity_context.get("has_data_mtz"))
            diag_info.append("  - has_model: %s" % sanity_context.get("has_model"))
            diag_info.append("  - has_map: %s" % sanity_context.get("has_map"))
            diag_info.append("  - experiment_type: %s" % sanity_context.get("experiment_type"))
            diag_info.append("  - workflow_state: %s" % sanity_context.get("state"))
            cat_files = sanity_context.get("categorized_files", {})
            if cat_files:
                diag_info.append("  - categorized: %s" % ", ".join([
                    "%s=%d" % (k, len(v) if isinstance(v, list) else 1)
                    for k, v in cat_files.items() if v
                ]))
            else:
                diag_info.append("  - categorized: (empty)")
            abort_msg = abort_msg + "\n\n" + "\n".join(diag_info)

            return {
                **state,
                "log_analysis": analysis or {},
                "metrics_history": metrics_history,
                "metrics_trend": metrics_trend,
                "workflow_state": workflow_state,
                "command": "STOP",
                "stop": True,
                "stop_reason": "red_flag",
                "red_flag_issues": [i.to_dict() for i in sanity_result.issues],
                "abort_message": abort_msg,
            }

    # ── Error classification (Fix 3, v115) ──────────────────────────────
    # Classify the previous cycle's failure (if any) for THINK/PLAN.
    # Sets error_classification and failure_count in state.
    error_classification = None
    failure_count = 0
    try:
        try:
            from libtbx.langchain.agent.error_classifier \
                import classify_error, count_consecutive_failures
        except ImportError:
            from agent.error_classifier \
                import classify_error, count_consecutive_failures

        # Only classify if we have log text (not first cycle)
        if log_text and cycle_number > 1:
            # What program just ran?
            last_program = ""
            if history:
                last_h = history[-1] if isinstance(
                    history[-1], dict) else {}
                last_program = last_h.get("program", "")
                last_result = (
                    last_h.get("result")
                    or last_h.get("status") or "")
                # Only classify if previous cycle failed
                if not str(last_result).startswith(
                        "SUCCESS"):
                    error_classification = classify_error(
                        log_text, last_program)
                    if error_classification.get(
                            "category") != "NO_ERROR":
                        failure_count = (
                            count_consecutive_failures(
                                history, last_program))
                        state = _log(state,
                            "PERCEIVE: Error classified:"
                            " %s (%s, %d consecutive"
                            " failures)"
                            % (error_classification[
                                   "category"],
                               error_classification[
                                   "error_message"
                               ][:80],
                               failure_count))
    except Exception:
        # error_classifier not available — skip
        pass

    # ── Directive stop check ──────────────────────────────────────────────
    # Check if user directives say we should stop (after_program, after_cycle,
    # metrics targets).  This fires at START of cycle N+1 based on cycle N
    # results — no extra program execution occurs.
    _dir_stop, _dir_reason = check_directive_stop(
        state.get("directives"), history, cycle_number,
        current_metrics=analysis)
    if _dir_stop:
        state = _log(state, "PERCEIVE: DIRECTIVE STOP — %s" % _dir_reason)
        return {
            **state,
            "log_analysis": analysis or {},
            "metrics_history": metrics_history,
            "metrics_trend": metrics_trend,
            "workflow_state": workflow_state,
            "command": "STOP",
            "stop": True,
            "stop_reason": "directive",
            "abort_message": _dir_reason,
        }

    # ── Consecutive-program cap ────────────────────────────────────────────
    # Guard against infinite loops where the same program runs repeatedly.
    _cap_stop, _cap_reason = check_consecutive_program_cap(history)
    if _cap_stop:
        state = _log(state, "PERCEIVE: CONSECUTIVE CAP — %s" % _cap_reason)
        return {
            **state,
            "log_analysis": analysis or {},
            "metrics_history": metrics_history,
            "metrics_trend": metrics_trend,
            "workflow_state": workflow_state,
            "command": "STOP",
            "stop": True,
            "stop_reason": "consecutive_cap",
            "abort_message": _cap_reason,
        }

    # ── MR routing: at most one of phenix.phaser / phenix.voyager.picard ──
    # Runs after every step above that can add programs (workflow
    # selection, directives, explicit-program and plan-stage injection).
    # Once MR has succeeded (either program), neither MR program is
    # offered again to a client that can run picard, however it was
    # added (explicit program, plan stage, directive).  The workflows
    # say the same (not_done: mr); this covers the injections that
    # bypass them.  Any other client is offered what it was before.
    # Done first and apart from the routing below, so that a failure
    # there cannot bring an MR program back.
    try:
        from libtbx.langchain.agent.workflow_engine import _mr_done
    except ImportError:
        from agent.workflow_engine import _mr_done
    try:
        if isinstance(workflow_state, dict) and \
                workflow_state.get("valid_programs") and \
                _mr_done(workflow_state.get("context") or {}) and \
                _mr_routing().client_supports_picard(
                    _mr_routing_info(state)):
            _mr_set = (_mr_routing().PHASER, _mr_routing().PICARD)
            _vp = [p for p in workflow_state["valid_programs"]
                   if p not in _mr_set]
            if len(_vp) != len(workflow_state["valid_programs"]):
                workflow_state["valid_programs"] = _vp
                state = _log(state, "PERCEIVE: MR already done; removed "
                             "the MR programs from the valid programs")
    except Exception as _mr_e:
        state = _log(state, "PERCEIVE: MR-done check skipped (%s)" % _mr_e)
    try:
        if isinstance(workflow_state, dict) and \
                workflow_state.get("valid_programs"):
            _vp, _note = _mr_routing().gate_mr_programs(
                list(workflow_state["valid_programs"]),
                _mr_routing_info(state))
            if _note:
                workflow_state["valid_programs"] = _vp
                state = _log(state, "PERCEIVE: " + _note)
    except Exception as _mr_e:
        # no routing: picard is not offered, and nothing is put in its
        # place (the programs offered are those offered before picard)
        state = _log(state, "PERCEIVE: MR routing skipped (%s)" % _mr_e)
        if isinstance(workflow_state, dict) and "phenix.voyager.picard" in (
                workflow_state.get("valid_programs") or []):
            workflow_state["valid_programs"] = [
                p for p in workflow_state["valid_programs"]
                if p != "phenix.voyager.picard"]

    return {
        **state,
        "log_analysis": analysis or {},
        "metrics_history": metrics_history,
        "metrics_trend": metrics_trend,
        "workflow_state": workflow_state,
        "error_classification": error_classification,
        "failure_count": failure_count,
    }


def _fallback_extract_metrics(log_text):
    """
    Fallback metric extraction using centralized patterns.

    This is used when the full log_parsers module is not available.
    It uses the PatternManager for consistent regex patterns.

    NOTE: This is a FALLBACK. The primary extraction should use
    phenix.phenix_ai.log_parsers.extract_all_metrics() which has
    program-specific parsing logic.
    """
    analysis = {}

    if not log_text:
        return analysis

    # Use centralized patterns for metric extraction
    # patterns is imported at module level

    # R-free and R-work: Use extract_last_float because refinement logs
    # contain multiple values (one per macro cycle) and we want the FINAL one
    # Shared helper -- see the note at the other call site.  This
    # fallback had the same column defect.
    from libtbx.langchain.agent.r_factors import extract_last_r_factors
    r_free, r_work = extract_last_r_factors(log_text)
    if r_free is not None:
        analysis["r_free"] = r_free
    if r_work is not None:
        analysis["r_work"] = r_work

    tfz = patterns.extract_float("metrics.tfz_score", log_text)
    if tfz is not None:
        analysis["tfz"] = tfz

    llg = patterns.extract_float("metrics.llg", log_text)
    if llg is not None:
        analysis["llg"] = llg

    map_cc = patterns.extract_float("metrics.map_cc", log_text, flags=re.IGNORECASE)
    if map_cc is not None:
        analysis["map_cc"] = map_cc

    resolution = patterns.extract_float("metrics.resolution_from_range", log_text, flags=re.IGNORECASE)
    if resolution is None:
        # Try space-separated range: "Resolution range: 47.3135 2.10001"
        if patterns.has_pattern("metrics.resolution_from_range_space"):
            range_match = patterns.search("metrics.resolution_from_range_space", log_text, flags=re.IGNORECASE)
            if range_match:
                try:
                    val1 = float(range_match.group(1))
                    val2 = float(range_match.group(2))
                    resolution = min(val1, val2)
                except (ValueError, IndexError):
                    pass
    if resolution is None:
        resolution = patterns.extract_float("metrics.resolution", log_text, flags=re.IGNORECASE)
    if resolution is not None:
        analysis["resolution"] = resolution

    # ASU copy count from Matthews coefficient analysis.
    # Xtriage prints: "Best guess :    4 copies in the ASU"
    # Guard: only accept a plain integer (1-30) to avoid "2 or 3"-style
    # strings and unrealistic values.
    _copies_m = re.search(
        r'Best\s+guess\s*:\s*(\d+)\s+cop',
        log_text, re.IGNORECASE)
    if _copies_m:
        try:
            _nc = int(_copies_m.group(1))
            if 1 <= _nc <= 30:
                analysis["n_copies"] = _nc
        except (ValueError, TypeError):
            pass

    # Error detection using patterns
    if patterns.has_pattern("system.phenix_failed"):
        error_match = patterns.search("system.phenix_failed", log_text)
        if error_match:
            analysis["error"] = error_match.group(1).strip()

    if "error" not in analysis and patterns.has_pattern("system.phenix_sorry"):
        sorry_match = patterns.search("system.phenix_sorry", log_text)
        if sorry_match:
            analysis["error"] = sorry_match.group(1).strip()

    # Program detection - delegate to canonical detect_program()
    try:
        from phenix.phenix_ai.log_parsers import detect_program
        detected = detect_program(log_text)
    except ImportError:
        detected = None
    if detected:
        analysis["program"] = detected

    return analysis


# =============================================================================
# NODE: PLAN
# =============================================================================

def parse_intent_json(llm_output):
    """Clean and parse LLM JSON output."""
    text = llm_output.strip()

    # Remove markdown code blocks if present
    if "```json" in text:
        text = text.split("```json")[1].split("```")[0]
    elif "```" in text:
        parts = text.split("```")
        if len(parts) >= 2:
            text = parts[1]

    # Remove any leading/trailing whitespace
    text = text.strip()

    try:
        intent = json.loads(text)
    except json.JSONDecodeError:
        # Fallback: try to find JSON object boundaries
        start = text.find("{")
        end = text.rfind("}") + 1
        if start >= 0 and end > start:
            intent = json.loads(text[start:end])
        else:
            raise ValueError("Could not parse JSON from LLM response: %s..." % text[:100])

    # Sanitize intent fields to ensure correct types
    # This prevents crashes when LLM returns unexpected types
    if not isinstance(intent.get("files"), dict):
        intent["files"] = {}
    if not isinstance(intent.get("strategy"), dict):
        intent["strategy"] = {}
    if not isinstance(intent.get("program"), (str, type(None))):
        intent["program"] = str(intent.get("program")) if intent.get("program") else None
    if not isinstance(intent.get("reasoning"), str):
        intent["reasoning"] = str(intent.get("reasoning", ""))

    return intent


def think(state):
  """
  Node: Expert Crystallographer Reasoning (v113+).

  Controlled by thinking_level in state:
    None: Pure pass-through (default).
    "basic": LLM reasoning with log analysis.
    "advanced": Full pipeline with structural
      validation, file metadata, and expert KB.
  """
  if not state.get("thinking_level"):
    return state
  try:
    try:
      from libtbx.langchain.agent.thinking_agent import run_think_node
    except ImportError:
      from agent.thinking_agent import run_think_node
    return run_think_node(state)
  except Exception as e:
    # Never crash the workflow
    debug_log = list(state.get("debug_log", []))
    debug_log.append("THINK: Import/call error: %s" % str(e))
    return {**state, "debug_log": debug_log}


def program_instead_of_stop(session_info, valid_programs, directives):
    """The program to run when the LLM chose STOP but the plan has
    stages still pending, or None if the STOP is to stand.

    The LLM sometimes stops after the first stage of a plan.  With
    plan_has_pending_stages set in session_info and a program other
    than STOP in valid_programs, its STOP is replaced: by the first
    of the directives' workflow_preferences.prefer_programs that is
    valid, otherwise by the first valid program.

    The STOP stands (None) when user_requested_stop is set in
    session_info (plan() passes session_info_for_stop(), in which the
    field counts only after a program has succeeded): the user asked
    for a stop in the advice, so the plan's remaining stages are no
    reason to run more than was asked for.
    A client that predates that field does not send it, and gets the
    replacement as before.
    """
    if not session_info.get("plan_has_pending_stages", False):
        return None
    if session_info.get("user_requested_stop", False):
        return None
    non_stop = [p for p in valid_programs if p != "STOP"]
    if not non_stop:
        return None
    prefer = ((directives or {})
              .get("workflow_preferences", {})
              .get("prefer_programs", []))
    for p in prefer:
        if p in non_stop:
            return p
    return non_stop[0]


def user_stop_condition_pending(stop_conditions, context,
                                experiment_type=None):
    """True while a condition of the user's own for the end of the
    run is not met, so that a stop request of the user does not count
    yet (session_info_for_stop):
    - the program to stop after (after_program with
      stop_after_requested; without that flag after_program is the
      plan's marker of its current stage) has not succeeded, or it
      has and the ligand it fitted is not yet in a refined model
      (needs_post_ligandfit_refine: agent/workflow_engine.py keeps
      the step open then, for the combine step and the refinement);
    - fewer refinements than max_refine_cycles have been run (counted
      as agent/workflow_engine.py counts them when it takes the
      refinement programs out: rsr_count for cryo-EM, else
      refine_count);
    - r_free_target or map_cc_target is not reached (no value yet, or
      one that is no finite number: not reached), unless
      max_refine_cycles is given and has been reached: the count is
      the user's upper limit.  With a target and max_refine_cycles
      both given, the request counts as soon as each target given is
      reached, also before the count is.

    Args:
        stop_conditions: dict, directives["stop_conditions"] (or None).
        context: dict, the workflow state's context (or None).
        experiment_type: str or None, "cryoem" or another.

    Returns:
        bool.
    """
    conditions = stop_conditions or {}
    context = context or {}
    target = (conditions.get("after_program")
              if conditions.get("stop_after_requested") else None)
    if target and (
            target not in (context.get("successful_programs") or ())
            or context.get("needs_post_ligandfit_refine")):
        return True
    def number(value):
        try:
            return float(value)
        except (TypeError, ValueError):
            return None
        except OverflowError:  # an integer too large for a float
            return float("inf") if value > 0 else float("-inf")
    def measured(value):
        # (a metric that is no finite number is no value)
        value = number(value)
        if value is None or not math.isfinite(value):
            return None
        return value
    r_free_target = number(conditions.get("r_free_target"))
    map_cc_target = number(conditions.get("map_cc_target"))
    target_pending = False
    if r_free_target is not None:
        r_free = measured(context.get("r_free"))
        if r_free is None or r_free > r_free_target:
            target_pending = True
    if map_cc_target is not None:
        map_cc = measured(context.get("map_cc"))
        if map_cc is None or map_cc < map_cc_target:
            target_pending = True
    limit = number(conditions.get("max_refine_cycles"))
    if limit is not None:
        count = number(context.get(
            "rsr_count" if experiment_type == "cryoem"
            else "refine_count")) or 0
        if not count < limit:
            return False
        if r_free_target is None and map_cc_target is None:
            return True
    return target_pending


def session_info_for_stop(session_info, program_succeeded,
                          stop_target_pending=False):
    """session_info as plan() passes it to program_instead_of_stop
    and stop_stands_for_user:
    user_requested_stop counts only after a program has succeeded
    under the advice that asked for the stop, and after the user's
    own conditions for the end of the run are met
    (user_stop_condition_pending).  Before that (no program
    has succeeded in the session; the advice is new on a resumed
    session: advice_changed, which the client clears after the first
    successful cycle; or stop_target_pending), a STOP of the LLM is
    replaced as for a client that does not send the field: a user who
    asked for a stop after some steps did not ask for a run without
    them.

    Args:
        session_info: dict.
        program_succeeded: bool, a program has succeeded in the session
            (successful_programs of the workflow state's context).
        stop_target_pending: bool, what user_stop_condition_pending
            returns for the user's directives.

    Returns:
        dict: session_info itself, or a copy with the field False.
    """
    if (session_info.get("user_requested_stop", False)
            and (not program_succeeded
                 or stop_target_pending
                 or session_info.get("advice_changed", False))):
        return dict(session_info, user_requested_stop=False)
    return session_info


def stop_stands_for_user(chosen_program, session_info, valid_programs):
    """True if the LLM's STOP is kept because the user asked for a stop,
    although STOP is not among valid_programs.

    The workflow offers STOP only at some steps (at the target, after
    validation); elsewhere an LLM STOP is replaced by a valid program.
    When the user's advice asked for a stop (user_requested_stop in
    session_info, as session_info_for_stop() gives it), the STOP
    stands instead.  False when STOP is valid
    anyway, when another program was chosen, and for a client that does
    not send the field.
    """
    return bool(chosen_program == "STOP"
                and "STOP" not in (valid_programs or [])
                and session_info.get("user_requested_stop", False))


def plan(state):
    """
    Node B: Decide Intent (LLM), with auto-stop on plateau.

    This node:
    0. Checks for forced retry (from error recovery) - bypasses all other logic
    1. Checks for auto-stop conditions (plateau, success)
       BUT: Suppresses auto-stop if there's an after_program directive that hasn't been fulfilled
    2. Optionally uses rules-only mode (no LLM)
    3. Constructs prompt with workflow state and metrics trend
    4. Calls LLM to decide next action
    5. Falls back to rules selector if LLM unavailable
    """
    # Early exit: upstream node (perceive) already decided to stop
    # (e.g. unsupported client version, fatal sanity check)
    if state.get("stop"):
        return state

    # 0. Check for forced retry (from error recovery)
    # This takes priority over everything else - when recovery is triggered,
    # we want to immediately retry the failed program with recovery flags
    session_info = state.get("session_info", {})
    force_retry = session_info.get("force_retry_program")

    # Debug: log what we received
    if session_info.get("recovery_strategies", {}):
        state = _log(state, f"PLAN: Recovery strategies present for files: {list(session_info.get('recovery_strategies', {}).keys())}")

    if force_retry:
        state = _log(state, f"PLAN: Forced retry of {force_retry} (error recovery)")

        # Emit event for transparency
        state = _emit(state, EventType.PROGRAM_SELECTED,
                      program=force_retry,
                      reason="error_recovery_retry",
                      forced=True)

        return {
            **state,
            "intent": {
                "program": force_retry,
                "reasoning": "Retrying with recovery flags after recoverable error",
                "strategy": {},  # Strategy will be merged from recovery_strategies in BUILD
                "files": {},
                "forced_retry": True
            },
            # Signal to clear the flag after this cycle
            "clear_force_retry": True
        }

    # 1. Check for auto-stop from metrics trend
    metrics_trend = state.get("metrics_trend", {})
    _ws_context = state.get("workflow_state", {}).get("context", {})
    # (read here: the auto-stop branch below clears advice_changed)
    _succeeded = _ws_context.get("successful_programs") or ()
    _stop_conds = ((state.get("directives") or {})
                   .get("stop_conditions") or {})
    _stop_info = session_info_for_stop(
        session_info, bool(_succeeded),
        stop_target_pending=user_stop_condition_pending(
            _stop_conds, _ws_context,
            experiment_type=session_info.get("experiment_type", "")))
    _stop_request_waits = _stop_info is not session_info

    if metrics_trend.get("should_stop"):
        reason = metrics_trend.get("reason", "Metrics indicate completion")

        # Suppress AUTO-STOP when the user provided new advice on resume.
        # New advice may request additional work (e.g. polder after a completed
        # ligand-fit workflow) that the original completion check couldn't anticipate.
        # We let the LLM plan for one cycle; if nothing new is needed it will stop again.
        if session_info.get("advice_changed", False):
            state = _log(state, "PLAN: AUTO-STOP suppressed — new advice provided on resume (%s)" % reason)
            # Clear the flag so the next cycle isn't also force-continued.
            # The session-level flag is cleared after the cycle in iterate_agent.
            session_info = {**session_info, "advice_changed": False}
            state = {**state, "session_info": session_info}
            # Fall through to normal LLM planning below

        # Check if there's an after_program directive that hasn't been fulfilled
        # In that case, we should NOT auto-stop until that program runs
        elif after_program := state.get("directives", {}).get("stop_conditions", {}).get("after_program"):
            # Check if the after_program has been run in history
            history = state.get("history", [])
            after_program_done = any(
                after_program.replace("phenix.", "") in
                (h.get("program", "") + h.get("command", "")).lower().replace("phenix.", "")
                for h in history if isinstance(h, dict)
            )

            if not after_program_done:
                # Suppress AUTO-STOP — user wants a specific program to run first.
                # BUT: do NOT suppress if the reason is EXCESSIVE consecutive
                # refinement — this means the agent is stuck in a loop (e.g.,
                # fallback keeps picking refine because ligandfit can't be built).
                # Indefinite suppression would burn cycles without progress.
                # NOTE (2026-08): this carve-out is currently unreachable.
                # It keys on metrics_analyzer's EXCESSIVE_REFINEMENT reason,
                # which requires 5 consecutive refines -- but
                # check_consecutive_program_cap stops the run at 3 and
                # returns from perceive long before this point.  The loop
                # it describes ("fallback keeps picking refine because
                # ligandfit can't be built") is therefore already caught
                # upstream, by a cap that applies to every program rather
                # than refinement alone.  Kept, not deleted: if the cap is
                # ever raised or made program-specific, this becomes live
                # again and is the right behaviour.
                if "EXCESSIVE" in reason:
                    state = _log(state,
                        "PLAN: AUTO-STOP triggered despite after_program=%s — "
                        "reason is EXCESSIVE refinement: %s" % (after_program, reason))
                    state = _emit(state, EventType.STOP_DECISION,
                        stop=True, reason=reason)
                    return {
                        **state,
                        "intent": {
                            "program": None,
                            "stop": True,
                            "stop_reason": reason,
                            "reasoning": (
                                "Automatically stopping: %s. %s. "
                                "Target program %s could not be run."
                            ) % (reason, metrics_trend.get("trend_summary", ""),
                                 after_program),
                            "files": {},
                            "strategy": {},
                        },
                        "stop": True,
                        "stop_reason": reason,
                    }
                # phenix.ligandfit can run with just a residue code (ligand_type=ATP)
                # or a ligand PDB, so we do NOT block on has_ligand_file here.
                state = _log(state, "PLAN: Suppressing AUTO-STOP because after_program=%s hasn't run yet" % after_program)
                # Continue to LLM planning instead of stopping
            else:
                # after_program has run AND metrics say stop.
                # BUT: if the plan still has pending stages
                # (e.g. ligandfit, polder after refine),
                # suppress AUTO-STOP and let the plan drive
                # the workflow forward.  The per-stage
                # after_program was injected by the plan to
                # force a specific program for THIS stage —
                # it doesn't mean the whole session is done.
                if session_info.get(
                        "plan_has_pending_stages", False):
                    state = _log(state,
                        "PLAN: Suppressing AUTO-STOP — "
                        "after_program=%s completed but "
                        "plan has pending stages (%s)"
                        % (after_program, reason))
                    metrics_trend = dict(metrics_trend)
                    metrics_trend["should_stop"] = False
                    metrics_trend["reason"] = (
                        "Suppressed: plan has pending "
                        "stages after %s" % after_program)
                    state = {**state,
                             "metrics_trend": metrics_trend}
                else:
                    # (after_program alone no longer triggers
                    # PERCEIVE hard stop as of v112.78 Bug 7;
                    # only PLAN auto-stop respects it.)
                    state = _log(state, "PLAN: AUTO-STOP triggered: %s (after_program=%s completed)" % (reason, after_program))
                    # Emit STOP_DECISION event
                    state = _emit(state, EventType.STOP_DECISION,
                        stop=True,
                        reason=reason)
                    return {
                        **state,
                        "intent": {
                            "program": None,
                            "stop": True,
                            "stop_reason": reason,
                            "reasoning": "Automatically stopping: %s. %s" % (
                                reason, metrics_trend.get("trend_summary", "")
                            ),
                            "files": {},
                            "strategy": {},
                        },
                        "stop": True,
                        "stop_reason": reason,
                    }

        # Suppress AUTO-STOP when user wants ligandfit but it hasn't run yet.
        # The advice preprocessor may extract prefer_programs=['phenix.ligandfit']
        # without setting after_program, so the check above doesn't fire.
        # Ligandfit requires refinement first (to produce map coefficients), so
        # we must allow refinement to run even if the model is already "at target".
        elif _ws_context.get("user_wants_ligandfit") and not _ws_context.get("ligandfit_done") and not _ws_context.get("has_ligand_fit"):
            state = _log(state,
                "PLAN: Suppressing AUTO-STOP — user wants ligandfit but it hasn't run yet "
                "(prefer_programs includes ligandfit)")
            # CRITICAL: Clear should_stop in the state's metrics_trend so that
            # downstream code (rules_selector, LLM prompt) doesn't re-trigger
            # the stop.  Without this, _mock_plan → rules_selector._should_stop
            # sees should_stop=True and returns STOP again, defeating the
            # suppression.
            metrics_trend = dict(metrics_trend)
            metrics_trend["should_stop"] = False
            metrics_trend["reason"] = "Suppressed: ligandfit prerequisite (refinement needed first)"
            state = {**state, "metrics_trend": metrics_trend}

        # Suppress AUTO-STOP when the plan has pending
        # stages.  The strategic plan (expert mode) maps
        # structure determination into stages; stopping
        # after the first stage (e.g. map improvement)
        # when model building and refinement remain is
        # premature.  Let the plan drive the workflow
        # forward.
        elif session_info.get("plan_has_pending_stages", False):
            state = _log(state,
                "PLAN: Suppressing AUTO-STOP — "
                "plan has pending stages (%s)" % reason)
            metrics_trend = dict(metrics_trend)
            metrics_trend["should_stop"] = False
            metrics_trend["reason"] = (
                "Suppressed: plan has pending stages")
            state = {**state,
                     "metrics_trend": metrics_trend}

        # v116.12 Fix #2 (defense-in-depth): Suppress AUTO-STOP when
        # workflow_engine.detect_step returned step="validate", which
        # means validation_done=False AND we've reached refinement
        # targets.  Without this, an upstream metrics_trend.should_stop
        # (e.g. cryo-EM CC>0.70 — see metrics_analyzer.py Fix #1) would
        # bypass the validation stage.  This is a second line of
        # defense in case plan_has_pending_stages is unset (no expert
        # plan, or the flag wasn't propagated through session_info).
        # Together with Fix #1 in metrics_analyzer.py, this ensures
        # validation runs before the workflow auto-stops.
        elif (state.get("workflow_state", {}).get("step_info", {}).get("step") == "validate"
              and not _ws_context.get("validation_done", False)):
            state = _log(state,
                "PLAN: Suppressing AUTO-STOP — "
                "workflow_engine says validate next, "
                "validation_done=False (%s)" % reason)
            metrics_trend = dict(metrics_trend)
            metrics_trend["should_stop"] = False
            metrics_trend["reason"] = (
                "Suppressed: validation step pending")
            state = {**state,
                     "metrics_trend": metrics_trend}

        else:
            # No after_program directive and no pending ligandfit, allow auto-stop
            # v116.12: Diagnostic dump before stopping — helps debug
            # cases where a stop fired despite a pending validation
            # stage. Captures the values that gated the elif chain.
            _step_info = state.get("workflow_state", {}).get("step_info", {})
            state = _log(state,
                "PLAN: AUTO-STOP context: "
                "plan_has_pending_stages=%r, "
                "step=%r, "
                "validation_done=%r, "
                "after_program=%r, "
                "experiment_type=%r" % (
                    session_info.get("plan_has_pending_stages", False),
                    _step_info.get("step"),
                    _ws_context.get("validation_done"),
                    state.get("directives", {})
                         .get("stop_conditions", {})
                         .get("after_program"),
                    state.get("workflow_state", {}).get("experiment_type"),
                ))
            state = _log(state, "PLAN: AUTO-STOP triggered: %s" % reason)
            # Emit STOP_DECISION event
            state = _emit(state, EventType.STOP_DECISION,
                stop=True,
                reason=reason)
            return {
                **state,
                "intent": {
                    "program": None,
                    "stop": True,
                    "stop_reason": reason,
                    "reasoning": "Automatically stopping: %s. %s" % (
                        reason, metrics_trend.get("trend_summary", "")
                    ),
                    "files": {},
                    "strategy": {},
                },
                "stop": True,
                "stop_reason": reason,
            }

    # ── Failure-driven pivot (Fix 3, v115) ────────────────────────
    # If the previous cycle failed and the error classifier says
    # pivot, exclude the failed program from valid_programs so
    # BOTH the LLM and rules_only modes choose something different.
    # Must run before rules_only check.
    error_classification = state.get("error_classification")
    if error_classification:
        try:
            try:
                from libtbx.langchain.agent \
                    .error_classifier import should_pivot
            except ImportError:
                from agent.error_classifier \
                    import should_pivot

            _last_prog = ""
            history = state.get("history", [])
            if history:
                _lh = history[-1] if isinstance(
                    history[-1], dict) else {}
                _last_prog = _lh.get("program", "")

            _do_pivot, _pivot_reason = should_pivot(
                history, _last_prog,
                error_classification)

            if _do_pivot and _last_prog:
                state = _log(state,
                    "PLAN: PIVOT -- %s" % _pivot_reason)
                workflow_state = state.get(
                    "workflow_state", {})
                vp = workflow_state.get(
                    "valid_programs", [])
                _short = _last_prog.replace(
                    "phenix.", "")
                filtered = [
                    p for p in vp
                    if p.replace("phenix.", "")
                    != _short]
                if filtered != vp and filtered:
                    workflow_state = dict(
                        workflow_state)
                    workflow_state[
                        "valid_programs"] = filtered
                    state = {
                        **state,
                        "workflow_state":
                            workflow_state}
                    state = _log(state,
                        "PLAN: Excluded %s, "
                        "remaining: %s"
                        % (_last_prog, filtered))
                elif (not filtered
                      or filtered == ["STOP"]):
                    state = _log(state,
                        "PLAN: No programs left "
                        "after excluding %s"
                        % _last_prog)

                # P4 fix: if the pivot reason includes 'session block',
                # add the program to session_blocked_programs so it stays
                # excluded across all future cycles (valid_programs is
                # reconstructed from scratch each cycle, so per-cycle
                # exclusion above does not persist).
                if "session block" in _pivot_reason:
                    blocked = list(
                        state.get(
                            "session_blocked_programs",
                            []))
                    if _last_prog not in blocked:
                        blocked.append(_last_prog)
                        state = {
                            **state,
                            "session_blocked_programs":
                                blocked}
                        state = _log(state,
                            "PLAN: SESSION BLOCK -- "
                            "%s added to "
                            "session_blocked_programs"
                            % _last_prog)
        except Exception:
            pass  # error_classifier not available

    # ── Consecutive-failure guard ─────────────────────────────────
    # If ANY program has failed 2+ consecutive times (the most
    # recent N entries for that program are all failures), remove
    # it from valid_programs.  This prevents autobuild/refine
    # cascade failures (e.g. AF_exoV_MRSAD: 4 consecutive
    # autobuild failures).  The pivot handler above only excludes
    # the *last* failed program for one cycle; this catches
    # repeated failures across multiple cycles.
    try:
        _history = state.get("history", [])
        if _history and len(_history) >= 2:
            try:
                from libtbx.langchain.agent \
                    .error_classifier \
                    import count_consecutive_failures
            except ImportError:
                from agent.error_classifier \
                    import count_consecutive_failures

            workflow_state = state.get(
                "workflow_state", {})
            vp = workflow_state.get(
                "valid_programs", [])
            _excluded = []
            for _prog in list(vp):
                if _prog == "STOP":
                    continue
                _consec = count_consecutive_failures(
                    _history, _prog)
                if _consec >= 2:
                    _excluded.append(_prog)
            if _excluded:
                filtered = [
                    p for p in vp
                    if p not in _excluded]
                if not filtered:
                    # All non-STOP programs excluded —
                    # add STOP so agent stops gracefully
                    # instead of spinning on failures.
                    filtered = ["STOP"]
                workflow_state = dict(
                    workflow_state)
                workflow_state[
                    "valid_programs"] = filtered
                state = {
                    **state,
                    "workflow_state":
                        workflow_state}
                state = _log(state,
                    "PLAN: CONSEC-FAIL guard — "
                    "excluded %s (2+ consecutive "
                    "failures), remaining: %s"
                    % (_excluded, filtered))
    except Exception as _cfe:
        state = _log(state,
            "PLAN: CONSEC-FAIL error — %s"
            % str(_cfe))

    # 2. Check for rules-only mode (no LLM)
    use_rules_only = state.get("use_rules_only", False) or state.get("use_yaml_mode", USE_RULES_SELECTOR)
    if use_rules_only:
        state = _log(state, "")
        state = _log(state, "=" * 60)
        state = _log(state, "NOTE: Running WITHOUT LLM (rules-only mode)")
        state = _log(state, "Program selection uses workflow rules only.")
        state = _log(state, "Set use_llm=True and configure an LLM provider")
        state = _log(state, "for smarter decision-making.")
        state = _log(state, "=" * 60)
        state = _log(state, "")
        return _mock_plan(state)

    # 3. Get provider from state
    provider = state.get("provider")
    if not provider:
        provider = os.getenv("LLM_PROVIDER", "google")

    # 3. Construct Prompt with workflow and metrics context
    workflow_state = state.get("workflow_state", {})

    # Pre-filter valid programs based on user advice
    # This ensures the LLM only sees programs the user wants
    user_advice = state.get("user_advice", "")
    if user_advice and workflow_state.get("valid_programs"):
        from libtbx.langchain.agent.rules_selector import RulesSelector
        selector = RulesSelector()
        filtered_programs = selector._apply_user_advice(
            workflow_state["valid_programs"], user_advice
        )
        if filtered_programs != workflow_state["valid_programs"]:
            state = _log(state, "PLAN: User advice filtered programs to: %s" % filtered_programs)
            # Create a copy to avoid modifying original
            workflow_state = dict(workflow_state)
            workflow_state["valid_programs"] = filtered_programs

    # Get directives from state
    directives = state.get("directives", {})

    # Get best_files from session_info
    session_info = state.get("session_info", {})
    best_files = session_info.get("best_files", {})

    # ── Self-correction context (Enhancement A, v115) ─────────────
    # When the previous cycle failed, inject structured error context
    # into user_advice so the planning LLM can make an informed
    # recovery decision.  This is the "self-correction" step from
    # the PLAN: instead of hoping implicit reasoning works, we give
    # the LLM the specific error and a suggestion.
    if error_classification and error_classification.get(
            "category") not in (None, "NO_ERROR"):
        _err_cat = error_classification["category"]
        _err_msg = error_classification.get(
            "error_message", "")[:120]
        _err_sug = error_classification.get(
            "suggestion", "")
        _err_context = (
            "\n[PREVIOUS CYCLE FAILED] %s: %s"
            % (_err_cat, _err_msg))
        if _err_sug:
            _err_context += (
                "\nSuggested fix: %s" % _err_sug)
        bad_params = error_classification.get(
            "bad_params", [])
        if bad_params:
            _err_context += (
                "\nBad parameters to remove: %s"
                % ", ".join(bad_params))
        _fc = state.get("failure_count", 0)
        if _fc >= 2:
            _err_context += (
                "\nThis program has failed %d "
                "consecutive times — choose a "
                "DIFFERENT program." % _fc)
        user_advice = (
            (user_advice or "") + _err_context)
        state = _log(state,
            "PLAN: Injected error context for "
            "self-correction (%s)" % _err_cat)

    # v116.16 DIAG: dump exactly what's being given to get_planning_prompt
    # — i.e. what the LLM will see for valid_programs and directives.
    # Gated on env var so it's a no-op for normal runs.
    # Enabled with PHENIX_AGENT_DIAG_PLAN=1.
    if os.environ.get("PHENIX_AGENT_DIAG_PLAN"):
        import json as _diag_json
        print("=" * 70)
        print("[DIAG_PLAN] BEFORE get_planning_prompt (PLAN node, LLM call)")
        print("=" * 70)
        print("[DIAG_PLAN]   state         = %r"
              % workflow_state.get("state"))
        print("[DIAG_PLAN]   step_info     = %r"
              % workflow_state.get("step_info"))
        print("[DIAG_PLAN]   valid_programs= %r"
              % workflow_state.get("valid_programs"))
        print("[DIAG_PLAN]   reason        = %r"
              % (workflow_state.get("reason") or "")[:200])
        try:
            print("[DIAG_PLAN]   directives    = %s"
                  % _diag_json.dumps(directives, indent=2))
        except Exception:
            print("[DIAG_PLAN]   directives    = %r" % directives)
        print("[DIAG_PLAN]   metrics_trend.should_stop = %r"
              % metrics_trend.get("should_stop"))
        print("[DIAG_PLAN]   metrics_trend.reason      = %r"
              % metrics_trend.get("reason"))
        print("[DIAG_PLAN]   metrics_trend.trend_summary = %r"
              % metrics_trend.get("trend_summary"))
        _si2 = state.get("session_info", {}) or {}
        print("[DIAG_PLAN]   plan_has_pending_stages   = %r"
              % _si2.get("plan_has_pending_stages", False))
        print("[DIAG_PLAN]   plan_next_stage_programs  = %r"
              % _si2.get("plan_next_stage_programs", None))
        print("[DIAG_PLAN]   user_advice (first 200ch) = %r"
              % (user_advice or "")[:200])
        print("=" * 70, flush=True)

    system_msg, user_msg = get_planning_prompt(
        history=state.get("history", []),
        analysis=state.get("log_analysis", {}),
        available_files=state.get("available_files", []),
        previous_attempts=state.get("previous_attempts", []),
        user_advice=user_advice,
        metrics_trend=metrics_trend,
        workflow_state=workflow_state,
        directives=directives,
        best_files=best_files
    )

    # v116.16 DIAG: dump the assembled user_msg so we see literally what
    # the LLM reads (VALID PROGRAMS line, Stop Conditions block, etc.).
    if os.environ.get("PHENIX_AGENT_DIAG_PLAN"):
        print("=" * 70)
        print("[DIAG_PLAN] ASSEMBLED PROMPT (user_msg, first 4000 chars)")
        print("=" * 70)
        print(user_msg[:4000] if user_msg else "<empty>")
        print("=" * 70, flush=True)

    # 4. Get LLM (with validation)
    llm, error = get_planning_llm(provider)

    if llm is None:
        state = _log(state, "PLAN: LLM error - %s" % error)
        return _handle_llm_failure(state, error)

    # 5. Call LLM with rate limit handling
    try:
        state = _log(state, "PLAN: Calling LLM (provider=%s)..." % provider)

        from langchain_core.messages import SystemMessage, HumanMessage

        messages = [
            SystemMessage(content=system_msg),
            HumanMessage(content=user_msg)
        ]

        # Try to use rate limit handler with pre-configured settings
        handler = None
        try:
            from libtbx.langchain.agent.rate_limit_handler import (
                get_google_handler, get_openai_handler, get_anthropic_handler,
                get_portkey_handler
            )
            if provider == "google":
                handler = get_google_handler()
            elif provider == "openai":
                handler = get_openai_handler()
            elif provider == "anthropic":
                handler = get_anthropic_handler()
            elif provider == "portkey":
                handler = get_portkey_handler()
        except ImportError:
            try:
                # Try relative import for standalone testing
                from agent.rate_limit_handler import (
                    get_google_handler, get_openai_handler, get_anthropic_handler,
                    get_portkey_handler
                )
                if provider == "google":
                    handler = get_google_handler()
                elif provider == "openai":
                    handler = get_openai_handler()
                elif provider == "anthropic":
                    handler = get_anthropic_handler()
                elif provider == "portkey":
                    handler = get_portkey_handler()
            except ImportError:
                pass  # No rate limit handler available

        if handler:
            # Create a list to capture state updates from log wrapper
            log_messages = []
            def log_wrapper(msg):
                log_messages.append(msg)

            def make_call():
                return llm.invoke(messages)

            response = handler.call_with_retry(make_call, log_wrapper)

            # Add any rate limit log messages to state
            for msg in log_messages:
                state = _log(state, "PLAN: %s" % msg)
        else:
            # No rate limit handler available, call directly
            response = llm.invoke(messages)

        try:
          from libtbx.langchain.core.llm import response_text
        except ImportError:
          from core.llm import response_text
        content = response_text(response)

        state = _log(state, "PLAN: LLM response received (%d chars)" % len(content))

        # Reset failure counter on success
        state = {**state, "llm_consecutive_failures": 0}

    except Exception as e:
        error_msg = str(e)
        state = _log(state, "PLAN: LLM call failed - %s" % error_msg)
        return _handle_llm_failure(state, error_msg)

    # 6. Parse Response
    try:
        intent = parse_intent_json(content)

        chosen_program = intent.get("program")
        state = _log(state, "PLAN: LLM selected program=%s" % chosen_program)

        # === VALIDATE INTENT AGAINST USER DIRECTIVES ===
        directives = state.get("directives", {})
        if directives:
            try:
                from libtbx.langchain.agent.directive_validator import validate_intent

                cycle_number = state.get("cycle_number", 1)
                history = state.get("history", [])
                attempt_number = state.get("attempt_number", 0)

                validation_result = validate_intent(
                    intent=intent,
                    directives=directives,
                    cycle_number=cycle_number,
                    history=history,
                    attempt_number=attempt_number,
                    log_func=lambda msg: None  # Suppress internal logs, we'll log summary
                )

                # Apply validated intent
                intent = validation_result["validated_intent"]

                # Log modifications
                for mod in validation_result.get("modifications", []):
                    state = _log(state, "PLAN: DIRECTIVE - %s" % mod)

                # Log warnings
                for warn in validation_result.get("warnings", []):
                    state = _log(state, "PLAN: DIRECTIVE WARNING - %s" % warn)

                # NOTE: Stop condition checking removed from here.
                # Stop conditions are checked post-execution in ai_agent._run_single_cycle()

                # Update chosen_program in case it was modified
                chosen_program = intent.get("program")

            except ImportError:
                state = _log(state, "PLAN: directive_validator not available, skipping validation")
            except Exception as e:
                state = _log(state, "PLAN: Directive validation error: %s" % str(e))

        # === VALIDATE LLM CHOICE AGAINST VALID_PROGRAMS ===
        # This is a simple check - all directive logic is handled upstream
        # by workflow_engine._apply_directives() which modifies valid_programs
        valid_programs = workflow_state.get("valid_programs", [])

        # === ENFORCE FORCED PROGRAM ===
        # When workflow directives specify a forced_program (e.g., from
        # after_program in a multi-step workflow), override the LLM's choice.
        # This takes precedence over explicit_program injection because the
        # directive system understands workflow ordering while explicit_program
        # is a simple text scan of user advice.
        forced_program = workflow_state.get("forced_program")
        if (forced_program and
                forced_program in valid_programs and
                chosen_program != forced_program and
                chosen_program != "STOP"):
            state = _log(state, "PLAN: Overriding LLM choice '%s' with forced_program '%s' "
                        "(from after_program directive)" % (chosen_program, forced_program))
            chosen_program = forced_program
            intent["program"] = forced_program
            intent["reasoning"] = (
                "Running %s (workflow directive). [LLM suggested: %s]"
                % (forced_program, intent.get("reasoning", "")[:200])
            )

        # Normalize: treat STOP request same as choosing "STOP" program
        # BUT: Only if the LLM didn't select a valid non-STOP program
        # This prevents cases where LLM says {program: "phenix.autosol", stop: true}
        # from incorrectly stopping instead of running the program
        if (chosen_program not in ("STOP", None)
                and _stop_info.get("user_requested_stop", False)):
            # A program the LLM named with stop=true, turned into STOP
            # just below because it is not valid at this step, is not
            # a STOP the LLM chose: the user's stop request does not
            # keep it.
            _stop_info = dict(_stop_info, user_requested_stop=False)
        if chosen_program == "STOP" or (intent.get("stop") and chosen_program not in valid_programs):
            chosen_program = "STOP"
            intent["program"] = "STOP"
            intent["stop"] = True  # Always set stop=True when program is STOP so BUILD short-circuits
        elif intent.get("stop") and chosen_program in valid_programs and chosen_program != "STOP":
            # LLM chose a valid program but also set stop=true
            # Trust the program choice - the stop might have been set for "after this program"
            state = _log(state, "PLAN: LLM set stop=true but also chose valid program %s, running program" % chosen_program)
            intent["stop"] = False  # Clear the stop flag since we have a valid program to run

        # Override STOP if user explicitly requested a program that hasn't run yet
        if chosen_program == "STOP":
            explicit_prog = session_info.get("explicit_program")
            if explicit_prog and explicit_prog in valid_programs:
                history = state.get("history", [])
                programs_run = {h.get("program") for h in history if isinstance(h, dict)}
                if explicit_prog not in programs_run:
                    state = _log(state, "PLAN: Overriding STOP - user explicitly requested %s which hasn't run yet" % explicit_prog)
                    chosen_program = explicit_prog
                    intent["program"] = explicit_prog
                    intent["stop"] = False
                    intent["reasoning"] = "Running user-requested program: %s" % explicit_prog

        # Override STOP if the plan has pending stages
        # with valid programs.  The LLM sometimes stops
        # after the first stage completes (e.g. after
        # resolve_cryo_em) without running model building
        # or refinement.  Fall back to rules selection
        # to pick the best program from valid_programs.
        # The override is not made when the user asked for
        # a stop (session_info user_requested_stop) and a
        # program has succeeded (session_info_for_stop): the
        # plan's remaining stages are then not a reason to
        # run more than was asked for.
        if (chosen_program == "STOP" and _stop_request_waits
                and ((session_info.get("plan_has_pending_stages", False)
                      and [p for p in valid_programs if p != "STOP"])
                     or "STOP" not in valid_programs)):
            state = _log(
                state,
                "PLAN: the user's stop request does not count yet "
                "(a condition of the user's for the end of the run "
                "is not met: session_info_for_stop)")
        if chosen_program == "STOP":
            pick = program_instead_of_stop(
                _stop_info, valid_programs,
                state.get("directives", {}))
            if pick is not None:
                state = _log(
                    state,
                    "PLAN: Overriding LLM STOP — "
                    "plan has pending stages. "
                    "Selecting %s from "
                    "valid_programs" % pick)
                chosen_program = pick
                intent["program"] = pick
                intent["stop"] = False
                intent["reasoning"] = (
                    "Plan has pending stages. "
                    "Running %s. [LLM wanted STOP]"
                    % pick)
            elif (_stop_info.get("plan_has_pending_stages", False)
                    and _stop_info.get("user_requested_stop", False)):
                state = _log(
                    state,
                    "PLAN: LLM STOP not replaced for the pending "
                    "plan stages — the user asked for a stop")

        # Quality floor: reject LLM STOP when metrics are
        # clearly below acceptable thresholds and there are
        # runnable programs.  This catches cases where the
        # expert assessment or LLM incorrectly concludes the
        # run is done (e.g. cryo-EM CC 0.67 with resolve_cryo_em
        # and real_space_refine still available).
        if chosen_program == "STOP":
            non_stop = [
                p for p in valid_programs if p != "STOP"]
            if non_stop:
                _ws = state.get("workflow_state", {})
                _ctx = _ws.get("context", {})
                _exp = _ws.get("experiment_type", "")
                _reject = False
                _floor_reason = ""

                if _exp == "cryoem":
                    _cc = _ctx.get("map_cc")
                    if _cc is not None and _cc < 0.70:
                        _reject = True
                        _floor_reason = (
                            "cryo-EM CC=%.3f < 0.70 "
                            "acceptable threshold"
                            % _cc)
                elif _exp == "xray":
                    _rf = _ctx.get("r_free")
                    _ab_done = _ctx.get(
                        "autobuild_done", False)
                    if (_rf is not None
                            and _rf > 0.50
                            and not _ab_done):
                        _reject = True
                        _floor_reason = (
                            "R-free=%.3f > 0.50 and "
                            "autobuild not yet attempted"
                            % _rf)

                if _reject:
                    # Prefer dock_in_map when model isn't placed
                    _dock_done = _ctx.get("dock_done", False)
                    if (_exp == "cryoem"
                            and _cc is not None and _cc < 0.10
                            and not _dock_done
                            and "phenix.dock_in_map" in non_stop):
                        pick = "phenix.dock_in_map"
                    else:
                        pick = non_stop[0]
                    state = _log(
                        state,
                        "PLAN: QUALITY FLOOR — "
                        "rejecting LLM STOP (%s). "
                        "Selecting %s"
                        % (_floor_reason, pick))
                    chosen_program = pick
                    intent["program"] = pick
                    intent["stop"] = False
                    intent["reasoning"] = (
                        "Quality floor: %s. "
                        "Running %s. "
                        "[LLM wanted STOP]"
                        % (_floor_reason, pick))

        # Unplaced model guard (cryo-EM): if CC < 0.10 and docking
        # hasn't been done, the model is clearly not placed in the
        # map.  Redirect to dock_in_map if available, regardless of
        # what the LLM/rules chose.  This catches cases like
        # groel_dock_refine where map_symmetry advances the state
        # past the dock_model step, and real_space_refine runs on
        # an unplaced model (CC ≈ 0.01).
        if chosen_program and chosen_program != "STOP":
            _ws = state.get("workflow_state", {})
            _ctx = _ws.get("context", {})
            _exp = _ws.get("experiment_type", "")
            if _exp == "cryoem":
                _cc = _ctx.get("map_cc")
                _dock_done = _ctx.get("dock_done", False)
                if (_cc is not None and _cc < 0.10
                        and not _dock_done
                        and chosen_program != "phenix.dock_in_map"
                        and "phenix.dock_in_map" in valid_programs):
                    _orig_program = chosen_program
                    state = _log(state,
                        "PLAN: UNPLACED MODEL — "
                        "CC=%.3f < 0.10 and dock_done=False. "
                        "Redirecting from %s to "
                        "phenix.dock_in_map"
                        % (_cc, _orig_program))
                    chosen_program = "phenix.dock_in_map"
                    intent["program"] = "phenix.dock_in_map"
                    intent["reasoning"] = (
                        "Unplaced model: CC=%.3f, "
                        "docking not done. Must dock "
                        "before refining. "
                        "[was: %s]"
                        % (_cc, _orig_program))

        # MR routing: for a client that can run picard, an LLM choice of
        # the MR program that is not offered becomes the MR program that
        # is (Phaser for picard, picard for Phaser).  For any other client
        # the choice is handled as before picard.
        try:
            if chosen_program and chosen_program not in valid_programs \
                    and _mr_routing().picard_eligible(
                        _mr_routing_info(state)):
                _routed, _note = _mr_routing().gate_program(
                    chosen_program, _mr_routing_info(state))
                if _note and _routed in valid_programs:
                    intent["program"] = chosen_program = _routed
                    state = _log(state, "PLAN: " + _note)
        except Exception as _mr_e:
            state = _log(state, "PLAN: MR routing skipped (%s)" % _mr_e)

        # Simple validation: is the chosen program in valid_programs?
        # A STOP that the user asked for stands although the
        # workflow does not offer STOP at this step (the quality
        # floor above has had its say).
        if stop_stands_for_user(chosen_program, _stop_info,
                                valid_programs):
            state = _log(
                state,
                "PLAN: LLM STOP kept — the user asked for a stop "
                "(STOP is not in valid_programs %s)" % valid_programs)
            if not intent.get("stop_reason"):
                intent["stop_reason"] = "Agent decided to stop"
        elif chosen_program is None or chosen_program not in valid_programs:
            if valid_programs:
                # If the LLM chose the after_program target but it's not yet in
                # valid_programs, the right response depends on whether the plan
                # can drive the workflow there via prerequisites:
                #
                # - Plan has pending stages → fall through to override (pick a
                #   valid program).  The workflow will progress through the
                #   prerequisite states until after_program becomes valid.
                #   This matches the architecture's intent for `after_program`
                #   as a "minimum-run guarantee" (per OVERVIEW.md §327,
                #   ARCHITECTURE.md §546–551, v112.78).
                #
                # - No plan / no pending stages → STOP with a clear error.
                #   Without a plan to drive the workflow, falling through to an
                #   arbitrary program would silently skip the user-requested
                #   sequence step.  This is the original v115 safety check
                #   (genuine config error or typo'd program name).
                #
                # v116.10: bug fix — previously, this STOP fired unconditionally
                # whenever the LLM picked the after_program target while it was
                # out of valid_programs.  On a fresh "predict and stop" request
                # at xray_initial, the LLM picks predict_and_build (the user's
                # target) but valid_programs=[xtriage] because xtriage hasn't
                # run yet.  The STOP fired at cycle 1 before xtriage could run,
                # producing the "not available at the current workflow step"
                # error.  The plan WAS pending — the fix is to let it drive.
                after_prog = (state.get("directives", {})
                              .get("stop_conditions", {})
                              .get("after_program"))
                if chosen_program and after_prog and chosen_program == after_prog:
                    if not session_info.get(
                            "plan_has_pending_stages", False):
                        # No plan-driven path to the target — genuine config
                        # error.  Surface it rather than running off-script.
                        _apna_msg = (
                            "Agent stopped: the program '%s' requested by the "
                            "stop_after directive is not available at the current "
                            "workflow step. Check that the program name is spelled "
                            "correctly and that the required input files are present."
                            % chosen_program
                        )
                        state = _log(state, "PLAN: LLM chose after_program '%s' but it is not in "
                            "valid_programs %s — stopping to avoid running off-script. "
                            "Check step/workflow YAML to ensure %s is listed for this workflow state." % (
                            chosen_program, valid_programs, chosen_program))
                        return {
                            **state,
                            "command": "STOP",
                            "stop": True,
                            "stop_reason": "after_program_not_available",
                            "abort_message": _apna_msg,
                            "validation_error": None,
                        }
                    # Plan has pending stages: log the situation but fall
                    # through to the override below.  The workflow will reach
                    # after_program via prerequisites — no need to STOP here.
                    state = _log(state,
                        "PLAN: LLM chose after_program '%s' but it is not in "
                        "valid_programs %s — plan has pending stages, falling "
                        "through to override (workflow will progress through "
                        "prerequisites until %s becomes valid)" % (
                            chosen_program, valid_programs, chosen_program))

                # Override to first valid program (or first non-STOP if available)
                override_program = next((p for p in valid_programs if p != "STOP"), valid_programs[0])
                original_reasoning = intent.get("reasoning", "")

                state = _log(state, "PLAN: LLM choice '%s' not in valid_programs: %s" % (
                    chosen_program or "none", valid_programs))
                state = _log(state, "PLAN: Selecting %s instead" % override_program)

                # Check if this was a user-requested program (from user_advice)
                user_advice = state.get("user_advice", "")
                # (not the text that the THINK node put before it for
                # an expert's stop: its word "stop" is not the user's)
                try:
                    from libtbx.langchain.agent.thinking_agent import (
                        EXPERT_STOP_ADVICE)
                except ImportError:
                    from agent.thinking_agent import EXPERT_STOP_ADVICE
                user_advice = user_advice.replace(EXPERT_STOP_ADVICE, "")
                user_requested = False
                if chosen_program and user_advice:
                    # Check if user explicitly mentioned this program
                    if chosen_program.lower() in user_advice.lower():
                        user_requested = True
                    # Also check for partial matches like "run refine" -> "phenix.refine"
                    program_short = chosen_program.replace("phenix.", "")
                    if program_short.lower() in user_advice.lower():
                        user_requested = True

                # Emit USER_REQUEST_INVALID event if user asked for this
                if user_requested:
                    # Determine why it's invalid
                    try:
                        from libtbx.langchain.knowledge.yaml_loader import get_all_programs
                        all_known_programs = get_all_programs()
                    except Exception:
                        all_known_programs = []  # Graceful degradation

                    if chosen_program in all_known_programs:
                        reason = "Not valid in current workflow state '%s'" % workflow_state.get("state", "unknown")
                        suggestion = "This program requires different conditions. %s" % workflow_state.get("reason", "")
                    else:
                        reason = "Unknown program (not supported by PHENIX AI Agent)"
                        suggestion = "Check the program name or use one of the available programs"

                    state = _emit(state, EventType.USER_REQUEST_INVALID,
                        requested_program=chosen_program,
                        reason=reason,
                        selected_instead=override_program,
                        valid_programs=valid_programs,
                        suggestion=suggestion)

                intent["program"] = override_program
                if chosen_program == _mr_routing().PICARD and \
                        override_program != _mr_routing().PHASER and \
                        _mr_routing().picard_eligible(
                            _mr_routing_info(state)):
                    # picard's strategy and files were chosen for MR: Phaser
                    # in its place keeps them, as before; they are not
                    # given to any other program run in its place.  For a
                    # client that cannot run picard, picard is a program
                    # not offered like any other, and its fallback keeps
                    # them, as before picard.
                    intent["strategy"] = {}
                    intent["files"] = {}
                intent["stop"] = False
                intent["stop_reason"] = None
                intent["reasoning"] = "Selected %s ('%s' not available). [Original: %s]" % (
                    override_program,
                    chosen_program or "no choice",
                    original_reasoning[:200] if original_reasoning else "none"
                )
            else:
                # No valid programs - shouldn't happen but handle gracefully
                state = _log(state, "PLAN: ERROR - no valid programs available")
                intent["stop"] = True
                intent["stop_reason"] = "No valid programs available"

        # If STOP is the chosen program and it's valid, set stop flags
        elif chosen_program == "STOP":
            state = _log(state, "PLAN: STOP is valid, allowing stop")
            intent["stop"] = True
            if not intent.get("stop_reason"):
                intent["stop_reason"] = "Agent decided to stop"

        # === EMIT PROGRAM_SELECTED EVENT ===
        final_program = intent.get("program")
        state = _emit(state, EventType.PROGRAM_SELECTED,
            program=final_program,
            reasoning=intent.get("reasoning", ""),
            source="llm",
            provider=provider)

        # Check if program was modified from LLM choice
        if chosen_program != final_program and chosen_program is not None:
            state = _emit(state, EventType.PROGRAM_MODIFIED,
                original=chosen_program,
                selected=final_program,
                reason="Not in valid_programs")

        # Emit STOP_DECISION if stopping
        if intent.get("stop"):
            state = _emit(state, EventType.STOP_DECISION,
                stop=True,
                reason=intent.get("stop_reason", "Agent decided to stop"))

        return {
            **state,
            "intent": intent,
            "stop": intent.get("stop", False),
            "stop_reason": intent.get("stop_reason")
        }

    except Exception as e:
        state = _log(state, "PLAN: Error parsing LLM output - %s" % str(e))
        state = _log(state, "PLAN: Raw response: %s" % content[:200])
        return {
            **state,
            "validation_error": "LLM JSON Parse Error: %s" % str(e)
        }


def _check_fatal_llm_error(error_msg, provider=None):
    """
    Check if an LLM error is fatal (won't resolve by retrying).

    Returns a user-friendly message if fatal, None if retryable.
    """
    import re

    error_lower = error_msg.lower() if error_msg else ""
    prov = provider or "google"
    others = [p for p in SUPPORTED_PROVIDERS if p != prov]
    alt_provider = others[0] if others else None

    def _alt_suggestion():
        lines = []
        if alt_provider:
            lines.append(
                "Try a different provider:  --provider=%s" % alt_provider
            )
        lines.append(
            "Or run rules-only mode:    --use_rules_only=True"
        )
        return "\n".join(lines)

    # API key IP address restriction
    if "ip address restriction" in error_lower or "API_KEY_IP_ADDRESS_BLOCKED" in error_msg:
        ip_match = re.search(r'originating IP address.*?(\d+\.\d+\.\d+\.\d+)', error_msg)
        ip_addr = ip_match.group(1) if ip_match else "unknown"
        return (
            "Your %s API key has an IP address restriction "
            "(blocked IP: %s).\n\n"
            "Fix: https://console.cloud.google.com/apis/credentials\n"
            "Add %s to the allowed list, or remove IP restrictions.\n\n"
            "%s"
        ) % (prov, ip_addr, ip_addr, _alt_suggestion())

    # Invalid API key
    if "api_key_invalid" in error_lower or "api key not valid" in error_lower:
        env_var = "%s_API_KEY" % prov.upper()
        return (
            "Your %s API key is not valid. "
            "Check the %s environment variable.\n\n"
            "%s"
        ) % (prov, env_var, _alt_suggestion())

    # Quota / rate limit exceeded
    if (("quota" in error_lower and "exceeded" in error_lower) or
            "resource_exhausted" in error_lower or
            "rate_limit_exceeded" in error_lower):
        # No periods or newlines before the action text — contains_sorry() in
        # rest/__init__.py truncates at the first '.' or '\n' and only skips
        # its "Please wait" suffix when "please" appears in the first chunk.
        if alt_provider:
            return (
                "Your %s API quota has been exceeded, "
                "please try another provider: --provider=%s "
                "or run with --use_rules_only=True"
            ) % (prov, alt_provider)
        else:
            return (
                "Your %s API quota has been exceeded, "
                "please run with --use_rules_only=True"
            ) % prov

    return None  # Retryable error


def _handle_llm_failure(state, error_msg):
    """
    Handle LLM failures with tracking and graceful degradation.

    After MAX_LLM_FAILURES consecutive failures, stops the workflow
    with a helpful message instead of silently falling back to rules-only mode.

    Special cases that stop IMMEDIATELY (no retries):
    - API key IP address restriction (won't resolve by retrying)
    - Invalid API key (won't resolve by retrying)

    Args:
        state: Current graph state
        error_msg: Error message from the LLM failure

    Returns:
        Updated state - either with graceful stop or fallback to rules
    """
    MAX_LLM_FAILURES = 3  # Stop after this many consecutive failures

    # Defensive: this is a failure handler and must never itself raise.
    # Callers pass str(e) or a string error today, but normalize here so a
    # None/non-string error can't turn a handled LLM failure into a crash
    # (which would abort the whole run -- worse than the degradation we report).
    if not isinstance(error_msg, str):
        error_msg = "unknown error" if error_msg is None else str(error_msg)

    # Check for FATAL errors that won't resolve by retrying
    provider = state.get("provider", "google")
    fatal_error = _check_fatal_llm_error(error_msg, provider=provider)
    if fatal_error:
        state = _log(state, "PLAN: FATAL LLM error - %s" % fatal_error)
        from libtbx.utils import Sorry
        raise Sorry("AI Agent cannot continue: %s" % fatal_error)

    # Track consecutive failures
    failures = state.get("llm_consecutive_failures", 0) + 1
    state = {**state, "llm_consecutive_failures": failures}

    state = _log(state, "PLAN: LLM failure %d/%d" % (failures, MAX_LLM_FAILURES))

    # LLM-unavailable observability.  Graph state is per-cycle (each cycle is a
    # fresh graph.invoke), so this CANNOT be a run-level flag here -- the
    # run-level aggregation lives on the driver (ai_agent.py via session.data).
    # What we do here, once per invoke, is:
    #   (1) emit a structured EventType.NOTICE event carrying a machine-readable
    #       discriminator (notice_kind="llm_unavailable").  This rides the
    #       `events` list, which is preserved by every downstream node and
    #       crosses the REST boundary identically for local and server runs;
    #       the driver detects it to set its run-level session.data flag.
    #   (2) log a human-readable line to debug_log (formatter-independent, shown
    #       at every verbosity), so the per-cycle notice is always user-visible.
    # The guard key is scoped to THIS invoke (route_after_validate can loop
    # validate->plan, calling this handler more than once per cycle); it is
    # deliberately NOT named like the driver's run-level key to avoid scope
    # confusion.
    if not state.get("llm_notice_emitted_this_invoke"):
        _prov = state.get("provider", "unknown")
        _human = (
            "LLM PROVIDER UNAVAILABLE -- provider '%s' could not be "
            "reached. This cycle is using RULES-BASED program selection (no "
            "LLM); decisions come from deterministic workflow rules, not the "
            "LLM, so results may differ from an LLM-driven run. Last error: %s"
        ) % (_prov, error_msg[:160])
        # (1) structured event for machine detection by the driver
        state = _emit(
            state, EventType.NOTICE,
            notice_kind="llm_unavailable",
            provider=_prov,
            message=_human,
        )
        # (2) human-readable line (debug_log; shown at all verbosities)
        state = _log(state, _human)
        state = {**state, "llm_notice_emitted_this_invoke": True}

    # Check if we should stop gracefully
    if failures >= MAX_LLM_FAILURES:
        state = _log(state, "PLAN: LLM unavailable after %d attempts" % failures)

        # Build helpful message for user
        provider = state.get("provider", "unknown")
        stop_message = (
            "The LLM service (%s) is currently unavailable after %d attempts. "
            "Last error: %s\n\n"
            "Options:\n"
            "  1. Wait and try again later\n"
            "  2. Run with --use_rules_only=True to continue without LLM\n"
            "  3. Check your API key and network connection"
        ) % (provider, failures, error_msg[:200])

        state = _log(state, "PLAN: Stopping - %s" % stop_message)

        # Return a STOP intent
        intent = {
            "program": "STOP",
            "stop": True,
            "stop_reason": stop_message,
            "reasoning": "LLM service unavailable after multiple attempts",
            "llm_unavailable": True,  # Flag for special handling
        }

        # Emit events
        state = _emit(state, EventType.STOP_DECISION,
            stop=True,
            reason="LLM service unavailable",
            llm_failures=failures,
            last_error=error_msg[:200])

        return {
            **state,
            "intent": intent
        }

    # Not at max failures yet - fall back to rules-based planning for this cycle
    state = _log(state, "PLAN: Falling back to rules-based planning for this cycle")
    return _mock_plan(state)


def _mock_plan(state):
    """
    Fallback planner when LLM is unavailable.

    Uses RulesSelector if available for intelligent selection,
    otherwise falls back to simple first-valid-program logic.
    """
    state = _log(state, "PLAN: Using fallback planner (no LLM)")

    workflow_state = state.get("workflow_state", {})
    valid_programs = workflow_state.get("valid_programs", [])
    metrics_trend = state.get("metrics_trend", {})

    # Use rules-based selection
    try:
        state = _log(state, "PLAN: Using RulesSelector for intelligent selection")

        # Get categorized files from workflow state
        files = workflow_state.get("categorized_files", {})

        # Build history info from state
        history_info = _extract_history_info(state)

        # Get log analysis for error handling
        log_analysis = state.get("log_analysis", {})

        # Get user advice
        user_advice = state.get("user_advice", "")

        intent = select_action_by_rules(
            workflow_state=workflow_state,
            files=files,
            metrics_trend=metrics_trend,
            history_info=history_info,
            user_advice=user_advice,
            log_analysis=log_analysis
        )

        state = _log(state, "PLAN: RulesSelector chose %s" % intent.get("program"))

        # F5 (v115): when the workflow reaches the 'complete' step and
        # RulesSelector fires a stop, use stop_reason='workflow_complete'
        # instead of whatever generic reason RulesSelector returned
        # (typically 'no_valid_programs').  This lets ai_agent.py F1 and
        # the Results tab show a success message rather than an error.
        _step_name = workflow_state.get("step_info", {}).get("step", "")
        if intent.get("stop") and _step_name == "complete":
            _success_msg = "Workflow complete — structure determination finished successfully."
            intent = {
                **intent,
                "stop_reason": "workflow_complete",
                "abort_message": _success_msg,
                "reasoning": intent.get("reasoning") or _success_msg,
            }

        # === EMIT PROGRAM_SELECTED EVENT ===
        state = _emit(state, EventType.PROGRAM_SELECTED,
            program=intent.get("program"),
            reasoning=intent.get("reasoning", ""),
            source="rules")

        if intent.get("stop"):
            state = _emit(state, EventType.STOP_DECISION,
                stop=True,
                reason=intent.get("stop_reason", "Rules-based decision"))

        return {
            **state,
            "intent": intent,
            "stop": intent.get("stop", False),
            "stop_reason": intent.get("stop_reason"),
            "abort_message": intent.get("abort_message") or state.get("abort_message"),
        }
    except Exception as e:
        state = _log(state, "PLAN: RulesSelector failed: %s, using simple fallback" % e)

    # Simple fallback if rules selector fails
    if not valid_programs:
        state = _log(state, "PLAN: No workflow state, cannot determine valid programs")
        _no_ws_msg = (
            "Agent stopped: the workflow engine could not determine a current "
            "state. Check that the expected input files are present in the "
            "working directory, then re-run."
        )
        return {
            **state,
            "intent": {
                "program": None,
                "reasoning": _no_ws_msg,
                "files": {},
                "strategy": {},
                "stop": True,
                "stop_reason": "no_workflow_state",
                "abort_message": _no_ws_msg,
            },
            "command": "STOP",
            "stop_reason": "no_workflow_state",
            "abort_message": _no_ws_msg,
        }

    # Pick first valid program (excluding STOP unless it's the only option)
    if len(valid_programs) == 1:
        program = valid_programs[0]
    else:
        program = next((p for p in valid_programs if p != "STOP"), valid_programs[0])

    if program == "STOP":
        # F5 (v115): distinguish genuine workflow completion from a stuck state.
        # If the workflow engine reached the 'complete' step, this is success —
        # use stop_reason='workflow_complete' and a positive message.
        _step_name = workflow_state.get("step_info", {}).get("step", "")
        if _step_name == "complete":
            _stop_reasoning = (
                "Workflow complete — structure determination finished successfully."
            )
            mock_intent = {
                "program": None,
                "reasoning": _stop_reasoning,
                "files": {},
                "strategy": {},
                "stop": True,
                "stop_reason": "workflow_complete",
                "abort_message": _stop_reasoning,
            }
        else:
            # Build an informative message that names any session-blocked programs
            # so the user knows why no programs are available (v115 F4).
            _blocked = state.get("session_blocked_programs", [])
            if _blocked:
                _blocked_str = ", ".join(_blocked)
                _stop_reasoning = (
                    "No valid programs remain. "
                    "The following programs were blocked after repeated failures: %s. "
                    "Check the log for details or restart with different settings."
                    % _blocked_str
                )
            else:
                _stop_reasoning = "Fallback: No valid programs available, stopping."
            mock_intent = {
                "program": None,
                "reasoning": _stop_reasoning,
                "files": {},
                "strategy": {},
                "stop": True,
                "stop_reason": "no_valid_programs",
                "abort_message": _stop_reasoning,
            }
    else:
        mock_intent = {
            "program": program,
            "reasoning": "Fallback: LLM unavailable, using first valid program from workflow state.",
            "files": {},  # Empty = let builder auto-select
            "strategy": {},
            "confidence": "low",
            "stop": False,
            "stop_reason": None
        }

    # === EMIT PROGRAM_SELECTED EVENT ===
    final_program = mock_intent.get("program")
    state = _emit(state, EventType.PROGRAM_SELECTED,
        program=final_program,
        reasoning=mock_intent.get("reasoning", ""),
        source="rules" if "RulesSelector" in str(state.get("debug_log", [])) else "fallback")

    if mock_intent.get("stop"):
        state = _emit(state, EventType.STOP_DECISION,
            stop=True,
            reason=mock_intent.get("stop_reason", "Fallback decision"))

    return {
        **state,
        "intent": mock_intent,
        "stop": mock_intent.get("stop", False),
        "stop_reason": mock_intent.get("stop_reason"),
        # Propagate abort_message to state top-level so run_ai_agent.py
        # picks it up via final_state["abort_message"] (v115 F4).
        "abort_message": mock_intent.get("abort_message") or state.get("abort_message"),
    }


def _extract_history_info(state):
    """
    Extract history info from state for rules selector.

    This function extracts the subset of history info needed by the rules
    selector from the workflow_state context, which is already computed
    by detect_workflow_state() in the PERCEIVE node.

    Previously this duplicated history analysis logic. Now it simply
    extracts the relevant fields from the pre-computed workflow context.
    """
    # Get the pre-computed context from workflow_state
    workflow_state = state.get("workflow_state", {})
    context = workflow_state.get("context", {})

    # Extract the fields that rules_selector needs
    history_info = {
        "refine_count": context.get("refine_count", 0),
        "rsr_count": context.get("rsr_count", 0),
        "twin_law": context.get("twin_law"),
        "has_ncs": context.get("has_ncs", False),
        "cycle_number": state.get("cycle_number", 1),
    }

    return history_info


# =============================================================================
# PHIL STRATEGY VALIDATION (Fix 4, v115)
# =============================================================================

def _estimate_anomalous_sites(atom_type, categorized_files):
    """Estimate anomalous sites from sequence (Fix I5).

    Reads sequence file(s) and counts residues that
    contain the anomalous scatterer:
      Se → count Met (each has 1 Se)
      S  → count Cys + Met (each has 1 S)
      Fe, Zn, etc. → cannot estimate from sequence

    Args:
        atom_type: Element symbol (e.g., "Se", "S")
        categorized_files: dict from file categorizer

    Returns:
        int or None — estimated site count, or None
        if cannot estimate.
    """
    atom_upper = (atom_type or "").upper().strip()
    if atom_upper not in ("SE", "S"):
        return None

    # Read sequence files
    seq_files = categorized_files.get("sequence", [])
    if not seq_files:
        return None

    total_sites = 0
    for sf in seq_files:
        seq = _read_sequence(sf)
        if not seq:
            continue
        seq_upper = seq.upper()
        if atom_upper == "SE":
            total_sites += seq_upper.count("M")
        elif atom_upper == "S":
            total_sites += (
                seq_upper.count("C")
                + seq_upper.count("M"))

    return total_sites if total_sites > 0 else None


def _read_sequence(filepath):
    """Read a sequence from a FASTA/seq/dat file.

    Returns the concatenated sequence string (no headers,
    no whitespace), or empty string on failure.
    """
    try:
        with open(filepath, "r", encoding='utf-8') as f:
            lines = f.readlines()
        seq_lines = []
        for line in lines:
            line = line.strip()
            if not line or line.startswith(">"):
                continue
            # Skip non-sequence lines
            if any(c.isdigit() for c in line[:5]):
                continue
            seq_lines.append(line)
        return "".join(seq_lines)
    except Exception:
        return ""


def _validate_phil_strategy(program, strategy, state):
    """Validate LLM strategy against program's known PHIL params.

    Delegates to phil_validator.validate_phil_strategy() and logs
    any stripped parameters to the graph state.

    Never raises — returns strategy unchanged if validation
    cannot be performed.
    """
    if not strategy or not program:
        return strategy, state
    try:
        try:
            from libtbx.langchain.agent.phil_validator \
                import validate_phil_strategy
        except ImportError:
            from agent.phil_validator \
                import validate_phil_strategy
        cleaned, stripped = validate_phil_strategy(
            program, strategy)
        if stripped:
            names = ", ".join(
                "%s=%s" % (k, v)
                for k, v in stripped)
            state = _log(state,
                "BUILD: PHIL VALIDATION — stripped %d "
                "unrecognized param(s) for %s: %s"
                % (len(stripped), program, names))
        return cleaned, state
    except Exception:
        # phil_validator not available — skip
        return strategy, state


# =============================================================================
# NODE: BUILD
# =============================================================================

def _build_with_new_builder(state):
    """
    Build command using the new unified CommandBuilder.

    This is a simpler implementation that delegates all complexity
    to CommandBuilder, which handles:
    - File selection (with priorities)
    - Strategy building (with output_prefix)
    - Invariant application (resolution, R-free flags, etc.)
    - Command assembly
    """
    intent = state.get("intent", {})

    if intent.get("stop") or intent.get("program") == "STOP":
        state = _log(state, "BUILD: Stop requested, no command needed")
        return {**state, "command": "STOP"}

    program = intent.get("program", "phenix.refine")
    available_files = state.get("available_files", [])

    # MR routing at command construction: a plan, a resumed session or the
    # LLM may name the MR program the client cannot (or should not) run.
    try:
        _mr_prog, _note = _mr_routing().gate_program(
            program, _mr_routing_info(state))
        _valid = (state.get("workflow_state") or {}).get("valid_programs")
        if _note and program == _mr_routing().PICARD and \
                not _mr_routing().picard_eligible(_mr_routing_info(state)):
            # picard is no program for this client, as before picard
            _msg = "%s cannot run for this client (%s): no command" % (
                program, _note)
            state = _log(state, "BUILD: " + _msg)
            return {**state, "command": "", "validation_error": _msg}
        if _note and _mr_routing().skipped(
                _mr_prog, _mr_routing_info(state)):
            # the other MR program is skipped (skip_programs): it is
            # not run in place of this one
            state = _log(state, "BUILD: %s; %s is skipped: no command" % (
                _note, _mr_prog))
            return {**state, "command": "STOP"}
        # (an empty list offers nothing; only a missing one says nothing)
        if _note and _valid is not None and _mr_prog not in _valid:
            if program in _valid:
                # the routed program is not offered, the chosen one is:
                # it runs as chosen
                state = _log(state, "BUILD: %s; %s is not offered, %s "
                             "runs as chosen" % (_note, _mr_prog, program))
                _note = None
            else:
                # neither is offered (MR is done, or not yet possible)
                _msg = "%s; %s is not offered" % (_note, _mr_prog)
                state = _log(state, "BUILD: " + _msg)
                return {**state, "command": "", "validation_error": _msg}
        if _note:
            program = _mr_prog
            intent = dict(intent, program=program)
            state = {**state, "intent": intent}
            state = _log(state, "BUILD: " + _note)
    except Exception as _mr_e:
        # no routing here: a program offered runs as chosen (PERCEIVE
        # has offered only what the client can run, or, if its routing
        # failed too, has removed picard); picard not offered gives
        # Phaser where Phaser is offered or no list of programs exists,
        # else no command (an empty list offers nothing)
        state = _log(state, "BUILD: MR routing skipped (%s)" % _mr_e)
        _valid = (state.get("workflow_state") or {}).get("valid_programs")
        if program == "phenix.voyager.picard" and (
                _valid is None or program not in _valid):
            if _valid is not None and "phenix.phaser" not in _valid:
                return {**state, "command": "", "validation_error":
                        "MR routing failed; phenix.phaser is not offered"}
            program = "phenix.phaser"
            intent = dict(intent, program=program)
            state = {**state, "intent": intent}

    # Get the CommandBuilder and CommandContext classes
    CommandBuilder, CommandContext = _get_command_builder()
    raw_strategy = intent.get("strategy", {})
    if not isinstance(raw_strategy, dict):
        state = _log(state, "BUILD: LLM returned invalid strategy type, using empty dict")
        raw_strategy = {}

    # Log strategy for debugging
    if raw_strategy:
        strategy_summary = ", ".join(["%s=%s" % (k, v) for k, v in raw_strategy.items()])
        state = _log(state, "BUILD: Strategy from intent: {%s}" % strategy_summary)
    else:
        state = _log(state, "BUILD: No strategy in intent")

    # Correct LLM file paths (map basenames to actual paths)
    llm_files = intent.get("files", {})
    corrected_files = {}
    basename_to_path = {os.path.basename(f): f for f in available_files}

    if llm_files:
        for slot, filepath in llm_files.items():
            if filepath:
                if isinstance(filepath, list):
                    corrected = []
                    for fp in filepath:
                        basename = os.path.basename(fp) if fp else ""
                        if basename in basename_to_path:
                            corrected.append(basename_to_path[basename])
                    if corrected:
                        corrected_files[slot] = corrected
                else:
                    basename = os.path.basename(filepath)
                    if basename in basename_to_path:
                        corrected_files[slot] = basename_to_path[basename]

    # Validate LLM file assignments against input_priorities
    # exclude_categories.  This catches the common error where
    # the LLM assigns a half-map to the full_map slot.
    # The CommandBuilder also checks this, but catching it
    # here removes the bad assignment before it propagates.
    if corrected_files:
        _cat_files = state.get(
            "workflow_state", {}).get(
            "categorized_files", {})
        if _cat_files:
            try:
                try:
                    from libtbx.langchain.knowledge \
                        .yaml_loader \
                        import get_program as _gp
                except ImportError:
                    from knowledge.yaml_loader \
                        import get_program as _gp
                _pdef = _gp(program) if program else None
                if _pdef:
                    _ip = _pdef.get(
                        "input_priorities", {})
                    _to_remove = []
                    for _sl, _fp in corrected_files.items():
                        if isinstance(_fp, list):
                            continue
                        _sl_ip = _ip.get(_sl, {})
                        _excl = _sl_ip.get(
                            "exclude_categories", [])
                        if not _excl:
                            continue
                        _fb = os.path.basename(
                            _fp) if _fp else ""
                        for _ec in _excl:
                            _cf = _cat_files.get(_ec, [])
                            _cb = [os.path.basename(f)
                                   for f in _cf]
                            if (_fp in _cf
                                or _fb in _cb):
                                state = _log(state,
                                    "BUILD: LLM assigned "
                                    "%s to '%s' slot but "
                                    "file is in excluded "
                                    "category '%s' — "
                                    "removing" % (
                                        _fb, _sl, _ec))
                                _to_remove.append(_sl)
                                break
                    for _sl in _to_remove:
                        del corrected_files[_sl]
            except Exception:
                pass

    # Build context from state
    session_info = state.get("session_info", {})
    workflow_state = state.get("workflow_state", {})

    # Handle stepwise mode (maximum_automation=False)
    # Forces stop_after_predict=True for predict_and_build in both cryo-EM and X-ray
    strategy = dict(raw_strategy)

    # Rewrite LLM strategy keys that use shortened
    # or dotted PHIL paths to canonical strategy_flag
    # names that the CommandBuilder recognizes.
    _STRATEGY_REWRITES = {
        "phenix.refine": {
            # Existing: map to strategy_flag names (exact match)
            "reference_model.enabled":
                "reference_model_enabled",
            "reference_model.use_starting_model":
                "reference_model_use_starting",
            # New: normalize full PHIL paths to shortest valid
            # forms.  These pass via allowed_phil_prefixes
            # (substring match), not strategy_flags.
            "refinement.pdb_interpretation."
            "secondary_structure.enabled":
                "secondary_structure.enabled",
            "refinement.pdb_interpretation."
            "secondary_structure.protein.remove_outliers":
                "secondary_structure.protein.remove_outliers",
            "refinement.pdb_interpretation."
            "secondary_structure.input.file_name":
                "secondary_structure.input.file_name",
            "refinement.pdb_interpretation.ncs.type":
                "ncs.type",
            "refinement.pdb_interpretation.ncs.constraints":
                "ncs.constraints",
        },
        # phenix.resolve_cryo_em: no rewrites needed.
        # mask_atoms was removed (v115.07) — it's now in
        # _BLOCKED_PARAMS and stripped before rewrites run.
    }
    _s_rewrites = _STRATEGY_REWRITES.get(
        program, {})
    if _s_rewrites:
        for _old, _new in _s_rewrites.items():
            if _old in strategy:
                strategy[_new] = strategy.pop(_old)
                state = _log(state,
                    "BUILD: Rewrite strategy key "
                    "'%s' → '%s'" % (_old, _new))

    # === REFERENCE MODEL FILE EXCLUSION (Fix C, Tier 1) ===
    # When the strategy contains reference_model.file=FILENAME,
    # that file must NOT be used as the primary model input —
    # it's a restraint source, not a model to refine.  Without
    # this, the command builder may select it as the model,
    # giving "Wrong number of models" (two PDBs as positional
    # args) or wrong crystal symmetry.
    #
    # Inject the filename into file_preferences.exclude so the
    # command builder skips it during auto-fill.
    _ref_file = (strategy.get("reference_model.file")
                 or strategy.get("reference_model_file"))
    if _ref_file and isinstance(_ref_file, str):
        _ref_basename = os.path.basename(_ref_file)
        # Inject into directives.file_preferences.exclude
        _directives = session_info.setdefault("directives", {})
        _fprefs = _directives.setdefault("file_preferences", {})
        _excl = _fprefs.setdefault("exclude", [])
        if _ref_basename not in _excl:
            _excl.append(_ref_basename)
            state = _log(state,
                "BUILD: Excluding %s from primary model "
                "(reference_model.file)" % _ref_basename)

    if (workflow_state.get("automation_path") == "stepwise" and
        program == "phenix.predict_and_build"):
        current_state = workflow_state.get("state", "")
        # Apply to early workflow states where predict_and_build would run
        stepwise_states = ["cryoem_analyzed", "xray_initial", "xray_analyzed", "xray_placed"]
        if current_state in stepwise_states:
            strategy["stop_after_predict"] = True
            state = _log(state, "BUILD: Forcing stop_after_predict=True for stepwise mode")

    # Debug: log recovery strategies if present
    recovery_strategies = session_info.get("recovery_strategies", {})
    if recovery_strategies:
        state = _log(state, f"BUILD: Recovery strategies available for: {list(recovery_strategies.keys())}")

    # === AUTOBUILD REBUILD_IN_PLACE ===
    # When autobuild runs after a model already exists
    # (from autosol, previous autobuild, or refinement),
    # set rebuild_in_place=False so it builds a new model
    # from the density rather than adjusting the input.
    if program == "phenix.autobuild":
        if "rebuild_in_place" not in strategy:
            history = state.get("history", [])
            has_model = any(
                any(kw in str(h.get("program", "")).lower()
                    for kw in ("refine", "autosol",
                               "autobuild"))
                for h in history
            )
            if has_model:
                strategy["rebuild_in_place"] = False
                state = _log(state,
                    "BUILD: Set rebuild_in_place=False"
                    " (model already exists from"
                    " previous cycle)")
        # Fix I5 enhancement: if R-free > 0.45, force
        # rebuild_in_place=False — the MR model is too
        # poor to salvage by adjustment.
        _last_rfree = None
        for h in reversed(state.get("history", [])):
            # "analysis" is the declared HISTORY_ENTRY_FIELDS key; this
            # was the single site reading the old "metrics" spelling.
            _m = h.get("analysis", {})
            if "r_free" in _m:
                try:
                    _last_rfree = float(_m["r_free"])
                except (ValueError, TypeError):
                    pass
                break
        if (_last_rfree is not None
                and _last_rfree > 0.45
                and strategy.get(
                    "rebuild_in_place") is not False):
            strategy["rebuild_in_place"] = False
            state = _log(state,
                "BUILD: Force rebuild_in_place=False"
                " (R-free=%.3f > 0.45, poor MR model)"
                % _last_rfree)

        # Fix: When autobuild runs after autosol, the
        # refined MTZ has HL coefficients (HLA/HLB/HLC/HLD)
        # but no PHIB/FOM columns.  Autobuild crashes with
        # "Please either specify PHIB and HL coeffs or
        # neither".  Inject use_hl_if_present=False so
        # autobuild ignores the HL columns and uses the
        # map coefficients directly.
        if "use_hl_if_present" not in strategy:
            history = state.get("history", [])
            _after_autosol = any(
                "autosol" in str(
                    h.get("program", "")).lower()
                for h in history
            )
            if _after_autosol:
                strategy["use_hl_if_present"] = False
                state = _log(state,
                    "BUILD: Set use_hl_if_present=False"
                    " (autosol MTZ lacks PHIB/FOM)")

    # === MTZ LABEL INJECTION (Fix I1, v115) ===
    # When MTZ has multiple observation arrays, inject
    # explicit obs_labels to prevent xtriage/autosol crash.
    _mtz_programs = (
        "phenix.xtriage", "phenix.autosol",
        "phenix.phaser", "phenix.predict_and_build",
        "phenix.voyager.picard",
    )
    if (program in _mtz_programs
            and "obs_labels" not in strategy):
        _cat = workflow_state.get(
            "categorized_files", {})
        _arr_info = _cat.get("mtz_array_info", {})
        if _arr_info:
            # Find which data_mtz will be used
            _data_files = _cat.get(
                "data_mtz", [])
            for _df in _data_files:
                _ai = _arr_info.get(_df)
                if _ai:
                    # Ranking rule: use anomalous labels
                    # for SAD/MAD, merged otherwise
                    _is_sad = False
                    _exp = state.get(
                        "experiment_type", "")
                    _adv = (
                        state.get("project_advice", "")
                        or "")
                    _dir = state.get("directives", {})
                    _dir_ps = _dir.get(
                        "program_settings", {})
                    _dir_atom = (_dir_ps
                        .get("phenix.autosol", {})
                        .get("atom_type", ""))
                    _search = (
                        _exp + " " + _adv + " "
                        + _dir_atom).lower()
                    if any(kw in _search
                           for kw in (
                               "sad", "anomalous",
                               "mad", "mr-sad",
                               "mrsad", "se", "fe",
                               "selenium", "iron")):
                        _is_sad = True
                    if _is_sad and _ai.get("anomalous"):
                        strategy["obs_labels"] = (
                            _ai["anomalous"])
                        state = _log(state,
                            "BUILD: Injecting anomalous"
                            " labels=%s (SAD/MAD detected)"
                            % _ai["anomalous"])
                    elif _ai.get("merged"):
                        strategy["obs_labels"] = (
                            _ai["merged"])
                        state = _log(state,
                            "BUILD: Injecting merged"
                            " labels=%s (multi-array MTZ)"
                            % _ai["merged"])
                    break

    # === AUTOSOL SITES ESTIMATION (Fix I5, v115) ===
    # When atom_type is set but sites is not, estimate
    # the number of anomalous sites from the sequence.
    if (program == "phenix.autosol"
            and "sites" not in strategy):
        _atom_type = strategy.get("atom_type")
        if not _atom_type:
            # Check directives for atom_type
            _dir = state.get("directives", {})
            _ps = _dir.get("program_settings", {})
            _as = _ps.get("phenix.autosol", {})
            _atom_type = _as.get("atom_type")
            # Forward to strategy so CommandBuilder uses it
            if _atom_type:
                strategy["atom_type"] = _atom_type
                state = _log(state,
                    "BUILD: Forwarding atom_type=%s "
                    "from directives" % _atom_type)
        if _atom_type:
            _est = _estimate_anomalous_sites(
                _atom_type,
                workflow_state.get(
                    "categorized_files", {}))
            if _est and _est > 0:
                strategy["sites"] = _est
                state = _log(state,
                    "BUILD: Estimated %d %s sites "
                    "from sequence"
                    % (_est, _atom_type))

    # === MAP_SHARPENING RESOLUTION INJECTION (Fix I4) ===
    # Inject resolution from mtriage output so
    # map_sharpening doesn't have to guess.
    if (program == "phenix.map_sharpening"
            and "resolution" not in strategy):
        _res = (state.get("session_resolution")
                or workflow_state.get("resolution"))
        if _res:
            try:
                strategy["resolution"] = float(_res)
                state = _log(state,
                    "BUILD: Injecting resolution=%.2f"
                    " for map_sharpening"
                    % float(_res))
            except (ValueError, TypeError):
                pass

    # === POLDER SELECTION INJECTION ===
    # Polder requires selection= but LLM often omits it.
    # 1. Forward from directives if extracted by LLM
    # 2. Fall back to default "hetero and not water"
    if (program == "phenix.polder"
            and "selection" not in strategy):
        # Check directives for user-specified selection
        _dir = state.get("directives", {})
        _ps = _dir.get("program_settings", {})
        _polder_ps = _ps.get("phenix.polder", {})
        _sel = _polder_ps.get("selection")
        if _sel:
            strategy["selection"] = _sel
            state = _log(state,
                "BUILD: Forwarding polder selection="
                "'%s' from directives" % _sel)
        else:
            # Default: evaluate all ligands/cofactors
            strategy["selection"] = (
                "hetero and not water")
            state = _log(state,
                "BUILD: Applying default polder "
                "selection='hetero and not water'")

    # === PHASER COPIES INJECTION ===
    # Inject ASU copy count as phaser.search_copies when known.
    # Sources (in priority order):
    #   1. session_info["asu_copies"] — persisted from user directive or xtriage
    #   2. log_analysis["n_copies"] — same-cycle extraction from xtriage log
    #      (v115.05: fixes 1-cycle delay where session_info hasn't been
    #       updated yet because ai_agent.py post-processing hasn't run)
    #   3. directives program_settings.default.copies
    #   4. directives program_settings.phenix.phaser.copies
    if (program == "phenix.phaser"
            and "component_copies" not in strategy):
        _copies = session_info.get("asu_copies")
        if not _copies:
            # Same-cycle: PERCEIVE extracted n_copies from the
            # xtriage log THIS cycle, but session_info hasn't
            # been updated yet (round-trip through ai_agent.py).
            _copies = state.get(
                "log_analysis", {}).get("n_copies")
        if not _copies:
            _dir_c = state.get("directives", {})
            _ps_c = _dir_c.get("program_settings", {})
            _copies = (
                _ps_c.get("default", {}).get("copies")
                or _ps_c.get("phenix.phaser", {}).get("copies")
            )
        if _copies:
            try:
                _copies_int = int(_copies)
                if 1 <= _copies_int <= 30:
                    strategy["component_copies"] = _copies_int
                    _src = ("session" if session_info.get("asu_copies")
                            else "log_analysis" if state.get(
                                "log_analysis", {}).get("n_copies")
                            else "directives")
                    state = _log(state,
                        "BUILD: Injecting component_copies=%d "
                        "for phaser (source: %s)"
                        % (_copies_int, _src))
                else:
                    state = _log(state,
                        "BUILD: Skipping component_copies — "
                        "value %d is outside sane range 1-30"
                        % _copies_int)
            except (ValueError, TypeError):
                state = _log(state,
                    "BUILD: Skipping component_copies — "
                    "non-integer value %r" % (_copies,))

    # === PHIL STRATEGY VALIDATION (Fix 4, v115) ===
    # Strip LLM-injected params that aren't valid for this
    # program.  Must run AFTER all strategy rewrites/defaults
    # but BEFORE CommandContext creation.
    strategy, state = _validate_phil_strategy(
        program, strategy, state)

    # Create log wrapper that updates state
    build_logs = []
    def log_wrapper(msg):
        build_logs.append(msg)

    # === AUTO-FILL LIGAND CODE FOR LIGANDFIT ===
    # When the LLM selects ligandfit but doesn't put the ligand
    # code in the files dict, extract it from user advice.
    # Common patterns: "fit ATP", "ligand is ATP", "ligand ATP",
    # "The ligand to be fit is ATP".
    if (program == "phenix.ligandfit"
        and "ligand" not in corrected_files):
      user_advice = state.get("user_advice", "")
      # Also check strategy from LLM
      _lig_from_strategy = strategy.get("ligand", "")
      if _lig_from_strategy:
        _ls = str(_lig_from_strategy).strip()
        if (len(_ls) <= 4 and _ls.replace("_", "").isalnum()
            and "." not in _ls):
          corrected_files["ligand"] = _ls
          state = _log(state,
            "BUILD: Ligand code '%s' from LLM strategy"
            % _ls)
      if "ligand" not in corrected_files and user_advice:
        # What the advice names as the ligand: a ligand file of the
        # session, or a three-character residue code
        # (_ligand_named_in_advice).
        _lig_named, _lig_code = _ligand_named_in_advice(
          user_advice, _known_ligand_files(
            workflow_state.get("categorized_files"), session_info))
        if _lig_named:
          corrected_files["ligand"] = _lig_named
          state = _log(state,
            "BUILD: Ligand file %s is named in user advice"
            % _lig_named)
        elif _lig_code:
          corrected_files["ligand"] = _lig_code
          state = _log(state,
            "BUILD: Extracted ligand code '%s'"
            " from user advice" % _lig_code)

    # === OVERRIDE MODEL FOR REFINEMENT ===
    # The LLM often picks the original (unrefined) model
    # for subsequent refinement cycles.  Override with
    # the most recent refined model from categorized_files.
    if program in ("phenix.refine",
                    "phenix.real_space_refine"):
        categorized_files = workflow_state.get(
            "categorized_files", {})
        if program == "phenix.real_space_refine":
            _model_cats = [
                ("rsr_output", "RSR output"),
                ("docked", "docked model"),
                ("with_ligand", "model with ligand"),
            ]
        else:
            _model_cats = [
                ("refined", "refined model"),
                ("phaser_output", "Phaser output"),
                ("with_ligand", "model with ligand"),
            ]
        _best = None
        _src = None
        for _cat, _label in _model_cats:
            _cf = categorized_files.get(_cat, [])
            if _cf:
                _best = _cf[-1]  # most recent
                _src = _label
                break
        if _best:
            _llm_model = corrected_files.get("model")
            if _llm_model != _best:
                corrected_files["model"] = _best
                if _llm_model:
                    state = _log(state,
                        "BUILD: Overriding LLM model "
                        "with %s (%s)"
                        % (os.path.basename(_best),
                           _src))
                else:
                    state = _log(state,
                        "BUILD: Auto-filled model=%s "
                        "(%s)"
                        % (os.path.basename(_best),
                           _src))

    # P1B: apply think_file_overrides → patch categorized_files for this build.
    # Each key is a category name (e.g. "data_mtz"); value is an absolute path.
    # One-cycle lifetime: consume (clear) after reading so it doesn't persist.
    # The copy of categorized_files is only made when there are overrides to
    # apply, avoiding an unnecessary dict copy on the common (no-override) path.
    _think_overrides = state.get("think_file_overrides") or {}
    # A file that think put in after perceive looked may be on this
    # machine when no other is.
    _files_local = state.get("files_local", True) or _files_are_local(
        _files_build_may_read([], {"best_files": _think_overrides}),
        sample_size=None)
    if _think_overrides:
        _categorized_files = dict(workflow_state.get("categorized_files", {}))
        for _cat, _path in _think_overrides.items():
            if _path:
                state = _log(state,
                    "BUILD: think_file_override category=%s -> %s"
                    % (_cat, os.path.basename(str(_path))))
                _categorized_files[_cat] = (
                    _path if isinstance(_path, list) else [_path]
                )
        # Clear so next cycle starts clean
        state = {**state, "think_file_overrides": {}}
    else:
        # No overrides — pass the original dict directly.
        # CommandContext reads categorized_files but never mutates it,
        # confirmed by the fact that workflow_state (which holds the
        # same dict) persists unmodified across cycles.
        _categorized_files = workflow_state.get("categorized_files", {})

    # Create CommandContext
    _ws_res = workflow_state.get(
        "resolution")  # from xtriage/mtriage

    # === PHASER COPIES INJECTION (new builder path) ===
    # Inject ASU copy count into strategy for phaser.
    # Mirrors the injection in the old build() path.
    # Sources: session_info > log_analysis > directives.
    if (program == "phenix.phaser"
            and "component_copies" not in strategy):
        _copies = session_info.get("asu_copies")
        if not _copies:
            _copies = state.get(
                "log_analysis", {}).get("n_copies")
        if not _copies:
            _dir_c = state.get("directives", {})
            _ps_c = _dir_c.get("program_settings", {})
            _copies = (
                _ps_c.get("default", {}).get("copies")
                or _ps_c.get(
                    "phenix.phaser", {}).get("copies")
            )
        if _copies:
            try:
                _copies_int = int(_copies)
                if 1 <= _copies_int <= 30:
                    strategy["component_copies"] = (
                        _copies_int)
                    _src = (
                        "session"
                        if session_info.get("asu_copies")
                        else "log_analysis"
                        if state.get(
                            "log_analysis", {}).get(
                            "n_copies")
                        else "directives")
                    state = _log(state,
                        "BUILD: Injecting "
                        "component_copies=%d for phaser "
                        "(source: %s)"
                        % (_copies_int, _src))
                else:
                    state = _log(state,
                        "BUILD: Skipping "
                        "component_copies — value %d "
                        "outside range 1-30"
                        % _copies_int)
            except (ValueError, TypeError):
                state = _log(state,
                    "BUILD: Skipping "
                    "component_copies — "
                    "non-integer value %r"
                    % (_copies,))

    context = CommandContext(
        cycle_number=state.get("cycle_number", 1),
        experiment_type=session_info.get("experiment_type", ""),
        resolution=state.get("session_resolution") or _ws_res,
        best_files=session_info.get("best_files", {}),
        rfree_mtz=session_info.get("rfree_mtz"),
        categorized_files=_categorized_files,
        workflow_state=workflow_state.get("state", ""),
        history=state.get("history", []),
        llm_files=corrected_files if corrected_files else None,
        llm_strategy=strategy if strategy else None,
        recovery_strategies=recovery_strategies,
        mtz_rfree_map=_rfree_map_for_builder(
            session_info, state.get("history", []),
            state.get("available_files", []),
            state.get("names_of_several_files")),
        directives=state.get("directives", {}),
        log=log_wrapper,
        files_local=_files_local,
        client_capabilities=session_info.get("client_capabilities", []),
    )

    # Build command
    builder = CommandBuilder()
    command = builder.build(program, available_files, context)

    # Add builder logs to state
    for log_msg in build_logs:
        state = _log(state, log_msg)

    if not command:
        # Check if a prerequisite program is needed (e.g., mtriage for resolution)
        prereq_program, prereq_reason = builder.get_prerequisite()
        if prereq_program:
            state = _log(state, "BUILD: %s needs prerequisite: %s (%s)" % (
                program, prereq_program, prereq_reason))

            # Check skip_programs - if user said "don't run mtriage" we can't use it
            directives = state.get("directives", {})
            skip_programs = directives.get("workflow_preferences", {}).get("skip_programs", [])
            skip_normalized = [p.replace("phenix.", "") for p in skip_programs]
            prereq_normalized = prereq_program.replace("phenix.", "")

            if prereq_normalized in skip_normalized:
                state = _log(state, "BUILD: Prerequisite %s is in skip_programs - cannot satisfy requirement" %
                             prereq_program)
                state = _log(state, "BUILD: User requested %s but also asked to skip %s which provides %s" % (
                    program, prereq_program, prereq_reason.lower()))
                state = _emit(state, EventType.ERROR,
                    message="Cannot run %s: requires %s (skipped by user)" % (program, prereq_program),
                    details=prereq_reason)
                return {**state, "command": "", "validation_error":
                    "Cannot run %s: it requires resolution from %s, but %s is in skip_programs. "
                    "Either provide resolution= in your advice or allow %s to run." % (
                        program, prereq_program, prereq_program, prereq_program)}
            else:
                # Build the prerequisite command instead
                state = _log(state, "BUILD: Building prerequisite %s to get %s" % (
                    prereq_program, prereq_reason.lower()))

                prereq_build_logs = []
                def prereq_log_wrapper(msg):
                    prereq_build_logs.append(msg)

                prereq_context = CommandContext(
                    cycle_number=context.cycle_number,
                    experiment_type=context.experiment_type,
                    resolution=context.resolution,
                    best_files=context.best_files,
                    rfree_mtz=context.rfree_mtz,
                    categorized_files=context.categorized_files,
                    workflow_state=context.workflow_state,
                    history=context.history,
                    llm_files=None,  # Auto-select files for prerequisite
                    llm_strategy=None,
                    directives=context.directives,
                    log=prereq_log_wrapper,
                    files_local=context.files_local,
                    # (no prerequisite has a slot that depends on a
                    # capability today; passed on so that one would)
                    client_capabilities=context.client_capabilities,
                )

                prereq_builder = CommandBuilder()
                prereq_command = prereq_builder.build(prereq_program, available_files, prereq_context)

                # Add prereq builder logs to state
                for log_msg in prereq_build_logs:
                    state = _log(state, log_msg)

                if prereq_command:
                    state = _log(state, "BUILD: Running %s as prerequisite for %s" % (
                        prereq_program, program))

                    # Update intent to reflect what we're actually running
                    original_intent = state.get("intent", {})
                    prereq_intent = {
                        **original_intent,
                        "program": prereq_program,
                        "reasoning": (
                            "Prerequisite: %s requires resolution, which is not yet available. "
                            "Running %s first to determine resolution. "
                            "%s will be run on the next cycle."
                        ) % (program, prereq_program, program),
                        "original_program": program,  # Remember what user actually wanted
                    }

                    return {
                        **state,
                        "command": prereq_command,
                        "program": prereq_program,
                        "intent": prereq_intent,
                        "prerequisite_for": program,  # Signal to next cycle
                    }
                else:
                    state = _log(state, "BUILD: Failed to build prerequisite %s" % prereq_program)

        state = _log(state, "BUILD: Failed to build command for %s" % program)
        # Include which required slots couldn't be filled, so the user
        # understands what files are needed (e.g., "missing: ligand, map_coeffs_mtz")
        missing_slots = getattr(builder, '_last_missing_slots', None) if builder else None
        if missing_slots:
            error_msg = "Failed to build command (missing: %s)" % ", ".join(missing_slots)
        else:
            error_msg = "Failed to build command"
        state = _emit(state, EventType.ERROR, message=error_msg, details=program)
        return {**state, "command": "", "validation_error": error_msg}

    # Apply parameter fixes as safety net (catches model= in map_to_model, etc.)
    try:
        from libtbx.langchain.agent.planner import fix_program_parameters
        original_command = command
        command = fix_program_parameters(command, program)
        if command != original_command:
            state = _log(state, "BUILD_PROVENANCE: parameter_fixes.json removed/changed parameters:")
            state = _log(state, "BUILD_PROVENANCE:   before: %s" % original_command[:200])
            state = _log(state, "BUILD_PROVENANCE:   after:  %s" % command[:200])
    except ImportError:
        try:
            from agent.planner import fix_program_parameters
            original_command = command
            command = fix_program_parameters(command, program)
            if command != original_command:
                state = _log(state, "BUILD_PROVENANCE: parameter_fixes.json removed/changed parameters:")
                state = _log(state, "BUILD_PROVENANCE:   before: %s" % original_command[:200])
                state = _log(state, "BUILD_PROVENANCE:   after:  %s" % command[:200])
        except ImportError:
            pass  # No fix_program_parameters available

    # === POST-PROCESS COMMAND (Phase 1: sanitize, inject user params, crystal symmetry) ===
    # These transforms were previously applied only in ai_agent.py (client-side).
    # Moving them here ensures they run in the graph pipeline as single source of truth.
    try:
        try:
            from libtbx.langchain.agent.command_postprocessor import postprocess_command
        except ImportError:
            from agent.command_postprocessor import postprocess_command
    except ImportError:
        postprocess_command = None  # Module not available — client-side handles it

    if postprocess_command is not None:
        try:
            pre_postprocess = command
            directives = state.get("directives", {})
            user_advice = state.get("user_advice", "")
            # bad_inject_params is {program: [param_names]} — extract set for
            # this program.  Be defensive about types: after a JSON round-trip
            # across the REST boundary the value could arrive as None (missing
            # key deserialized to null) or a per-program value could be null;
            # json.loads never produces tuples, but None is a real possibility.
            # Coerce so .get()/set() can never raise.
            all_bad = state.get("bad_inject_params") or {}
            if not isinstance(all_bad, dict):
                all_bad = {}
            _prog_bad = all_bad.get(program) or []
            bad_set = set(_prog_bad)

            # Collect postprocess log messages for graph debug log
            _pp_logs = []
            command, _injected = postprocess_command(
                command, program_name=program, directives=directives,
                user_advice=user_advice, bad_inject_params=bad_set,
                log=lambda msg: _pp_logs.append(msg),
                return_injected=True)
            # (what the advice repeats of a setting the builder removed)
            command, _injected = builder.without_removed_settings(
                command, _injected)

            # Store injected params for catch-all blacklist (v112.76).
            # The client reads this from state to feed
            # _update_inject_fail_streak() after execution.
            state["last_injected_params"] = _injected

            if command != pre_postprocess:
                state = _log(state, "BUILD_POSTPROCESS: command modified by postprocess_command")
                state = _log(state, "BUILD_POSTPROCESS:   before: %s" % pre_postprocess[:200])
                state = _log(state, "BUILD_POSTPROCESS:   after:  %s" % command[:200])
                for _ppmsg in _pp_logs:
                    state = _log(state, "BUILD_POSTPROCESS: %s" % _ppmsg.strip())
        except Exception as _pp_err:
            # Non-fatal during shadow mode — client-side transforms are still active
            state = _log(state, "BUILD_POSTPROCESS: ERROR: %s (client-side fallback active)" % _pp_err)

    state = _log(state, "BUILD: Generated command: %s" % command[:150])
    state = _builder_notes_to_warnings(state, builder)

    # === LAST-RESORT LIGAND CODE INJECTION ===
    # If we built a ligandfit command but it has no ligand=,
    # the ligand code was lost in the pipeline. Extract it
    # from user_advice and append it directly.
    if (program == "phenix.ligandfit"
        and command
        and "ligand=" not in command):
      import re as _re_lig2
      _advice = state.get("user_advice", "")
      _lig_code = None
      # Check corrected_files first (extraction may have
      # put it there but the builder dropped it)
      _cf_lig = corrected_files.get("ligand", "")
      if _cf_lig and len(_cf_lig) <= 4 and _cf_lig.isalnum():
        _lig_code = _cf_lig
      # Check strategy
      if not _lig_code:
        _sl = strategy.get("ligand", "")
        if _sl and len(str(_sl)) <= 4 and str(_sl).isalnum():
          _lig_code = str(_sl)
      # Extract from advice text
      if not _lig_code and _advice:
        _lig_pats = [
          r'\bligand\s+(?:is|to\s+be\s+fit\s+is|code'
            r'|type|=)\s*[:\s]*([A-Z][A-Z0-9]{2})\b',
          r'(?:fit|place|dock)\s+(?:the\s+)?'
            r'(?:ligand\s+)?([A-Z][A-Z0-9]{2})\b',
          r'\b([A-Z][A-Z0-9]{2})\s+(?:ligand|into)',
        ]
        _SKIP_WORDS = advice_words.NOT_A_LIGAND_CODE
        for _pat in _lig_pats:
          _m = _re_lig2.search(_pat, _advice,
                               _re_lig2.IGNORECASE)
          if _m:
            _candidate = _m.group(1).upper()
            if _candidate not in _SKIP_WORDS:
              _lig_code = _candidate
              break
      if _lig_code:
        command = command + " ligand=%s" % _lig_code
        state = _log(state,
          "BUILD: Appended ligand=%s to ligandfit"
          " command (last-resort extraction)"
          % _lig_code)

    # === EMIT FILES_SELECTED EVENT (verbose level) ===
    selection_details = builder.get_selection_details()
    if selection_details:
        state = _emit(state, EventType.FILES_SELECTED, selections=selection_details)

    # === EMIT COMMAND_BUILT EVENT ===
    state = _emit(state, EventType.COMMAND_BUILT, command=command, program=program)

    return {
        **state,
        "command": command,
        "program": program,
        "corrected_files": corrected_files,
        "strategy": strategy,
        # Propagate forced_retry to top level so the LocalAgent/RemoteAgent
        # can include it in next_move for downstream duplicate-check bypass.
        "forced_retry": state.get("intent", {}).get("forced_retry", False),
    }


# The categories of the files that are ligands, and the keys under
# which the client's best files name one
_LIGAND_FILE_KEYS = ("ligand", "ligand_pdb", "ligand_cif")
# What the name of a file ends at in a text: the end of the text, a
# blank, a quote, a bracket, a mark of a sentence or of an emphasis,
# and dots before one of these ("fit ATP.pdb.").  Anything else goes
# on with the name ("ATP.pdb.gz", "ATP.pdb_old", "ATP.pdb.-backup"),
# and that name is not the known file's.
_NAME_ENDS = re.compile(
    u"\\.*(?:\\Z|[\\s\"'`*,;:!?|<>()\\[\\]{}\u201c\u201d\u2018\u2019])")
# Where a clause of the advice ends, and the words that may decline
# what a clause names after them ("we should not fit ATP.pdb; fit
# ATP instead"): the name of a file after such a word is not taken
# as the ligand.  (The wide tables of advice_words: a file is taken
# only where nothing casts a doubt on it.)
_CLAUSE_ENDS = re.compile(r"[.!?](?=\s)|[;\n]")
_DECLINES_WHAT_FOLLOWS = re.compile(
    r"\b" + advice_words.any_of(
        advice_words.MAY_DECLINE, advice_words.SETS_ASIDE) + r"\b",
    re.IGNORECASE)
# A three-character residue code
_CODE = r"(?P<code>" + advice_words.RESIDUE_CODE + r")\b"
_CODE_AT = re.compile(_CODE, re.IGNORECASE)
_FIT = r"\b" + advice_words.CODE_VERB + r"\s+"
_THE_LIGAND = r"(?:the\s+)?(?:ligand\s+)?"
# The places where the advice names the ligand of phenix.ligandfit:
# "ligand is ATP", "ligand code ATP", "fit [the] [ligand] ATP", "ATP
# ligand", "ATP into".  They are tried in this order.  After a
# fitting word (advice_words.CODE_VERB: "fit", "refit", "place",
# "dock" as words of their own: "replace ATP" fits nothing) the code
# is looked for in every reading of "the" and "ligand" ("fit the
# map" has the word "the" where a code may stand).  The pattern
# after it has no code: what stands after the fitting word, "the"
# and "ligand" may be a file in quotes or brackets or given by its
# path ("fit "ATP.pdb"", "fit the ligand (ATP.pdb)", "fit
# /w/ATP.pdb"), and the place begins where the match ends.
_LIGAND_PLACES = tuple(re.compile(_p, re.IGNORECASE) for _p in (
    r"\bligand\s+(?:is|to\s+be\s+fit\s+is|code"
    r"|type|=)\s*[:\s]*" + _CODE,
    r"\bligand[_\s]*(?:type|code|=)\s*" + _CODE,
    _FIT + _THE_LIGAND + _CODE,
    _FIT + _THE_LIGAND + u"[\"'`(\\[\u201c\u2018]?(?=\\S)",
    r"\b" + _CODE + r"\s+(?:ligand|into)",
))
# A place is declined where the words right before it reject it
# (advice_words.rejected_at: "do not fit ADP", "never try to place
# the ligand ADP", "skip the ADP ligand", "do not refine or fit
# ADP", and as one of a list of codes, "do not fit ADP, ATP or GDP
# into the map"; not "do not just fit ATP", which asks for more,
# and not "do not skip the ATP ligand"), or a word that says "not"
# stands right before its fitting word ("we cannot fit ADP", "ADP
# should not be ... " is not read), and nothing more is said of it
# after the place: what goes on with the code as the name of a file
# ("ADP.pdb"), "ligand", where of the session it is not to be
# fitted (advice_words.WHERE_OF_THE_SESSION), and then the end of
# the phrase.  "Do not fit ATP in chain B; fit it in chain A"
# declines a fit in chain B, not ATP.  (The text is in lower case.)
_NOTHING_MORE = re.compile(
    u"[^\\s,;!?]*[\"'`)\\]\u201d\u2019]?(?:\\s+ligand)?"
    + advice_words.WHERE_OF_THE_SESSION
    + u"\\s*(?:[.!?;,:\\n]|\\Z|(?:and|but|then|or|nor)\\b)")
# The fitting word of a code that a place has already named, and
# what may stand between the two: any fitting word of the shared
# table, also "add" and the forms in "-ing" ("we cannot add an ADP
# ligand", "avoid adding the ligand ADP"); "add TLS" is not at issue
# here as it is for the pattern of _FIT, which finds a code.  Both
# readings below are built from these two, so that the list knows
# every fitting word that the reading of one code knows.
_FIT_OF_A_CODE = advice_words.any_of(*advice_words.FITTING_VERBS)
_BEFORE_A_CODE = (
    r"(?:" + advice_words.ARTICLE + r"\s+)?(?:ligand\s+)?")
# A code as a thing of a list of rejected things: with a fitting
# word before it or without ("do not rebuild, place GDP or fit
# ADP", "do not rebuild, add an ADP ligand or fit ATP"), an article,
# and "ligand" before it or after it or without (the text is in
# lower case)
_CODE_IN_A_LIST = re.compile(
    r"(?:" + _FIT_OF_A_CODE + r"\s+)?" + _BEFORE_A_CODE
    + r"[a-z][a-z0-9]{2}\b(?:\s+ligand\b)?")
# The fitting word of a code, where it has one: right before the
# code, with an article and "ligand" between them or without, in
# whichever pattern of _LIGAND_PLACES the code was found ("we cannot
# fit an ADP ligand" has its code in the pattern "ADP ligand")
_FIT_BEFORE_CODE = re.compile(
    r"\b" + _FIT_OF_A_CODE + r"\s+" + _BEFORE_A_CODE + r"$")
_FIT_BEFORE_CODE_LOOK_BACK = 40
# "any" is no code ("fit any ligands"), but a file is looked for
# where it stands ("fit any/ATP.pdb", a ligand file ANY.pdb)
_NO_CODE_BUT_MAY_BEGIN_A_FILE = frozenset({"ANY"})
# ... and the code of which it is the article ("fit any GDP ligand")
_CODE_AFTER_ANY = re.compile(r"\s+(?:ligand\s+)?" + _CODE, re.IGNORECASE)


def _known_ligand_files(categorized_files, session_info):
    """The files known to be ligand files, in the order in which they
    are listed: those of the ligand categories, then the ligand files
    that the client's best files name."""
    files = []
    best = (session_info or {}).get("best_files")
    for source in (categorized_files, best):
        if not isinstance(source, dict):
            continue
        for key in _LIGAND_FILE_KEYS:
            value = source.get(key)
            for f in (value if isinstance(value, (list, tuple))
                      else [value]):
                if isinstance(f, str) and f and f not in files:
                    files.append(f)
    return files


class _LigandAdvice(object):
    """An advice as the reader of the ligand reads it: what is asked
    of every place in it is worked out once, so that the time does
    not grow with the number of places times the length of the text.

    Parameters
    ----------
    user_advice : str
        The advice.

    Attributes
    ----------
    text : str
        The advice.
    lower : str
        The advice in lower case, place by place.
    slashes : str
        The advice with "/" for each backslash.
    """

    def __init__(self, user_advice):
        self.text = user_advice
        self.lower = advice_words.lower_in_place(user_advice)
        self.slashes = user_advice.replace("\\", "/")
        # Each end of a clause, with the place from which it is
        # one: a mark of a sentence ends a clause only with the
        # blank after it, which stands before the place
        ends = [(end.start(), end.start() + (
                    1 if user_advice[end.start()] in ";\n" else 2))
                for end in _CLAUSE_ENDS.finditer(user_advice)]
        self._clause_ends = [end for end, _ in ends]
        self._clause_ends_from = [place for _, place in ends]
        declining = [(word.start(), word.end()) for word in
                     _DECLINES_WHAT_FOLLOWS.finditer(user_advice)]
        self._declining_starts = [start for start, _ in declining]
        self._declining_ends = [end for _, end in declining]

    def clause_start(self, place):
        """Where the clause of a place begins.

        Parameters
        ----------
        place : int
            A place in the advice.

        Returns
        -------
        int
            The place after the last end of a clause (_CLAUSE_ENDS,
            a single character) in the text before the place, or 0.
        """
        ends = bisect.bisect_right(self._clause_ends_from, place)
        return self._clause_ends[ends - 1] + 1 if ends else 0

    def declined_before(self, place):
        """Say whether a word that may decline what follows it
        (_DECLINES_WHAT_FOLLOWS) stands whole in the clause of a
        place, before the place.

        Parameters
        ----------
        place : int
            A place in the advice.

        Returns
        -------
        bool
        """
        first = bisect.bisect_left(
            self._declining_starts, self.clause_start(place))
        return (first < len(self._declining_ends)
                and self._declining_ends[first] <= place)

    def rejects_place(self, found):
        """Say whether the words before a place of _LIGAND_PLACES
        reject what is fitted there: they reject the place, or the
        fitting word of its code (_FIT_BEFORE_CODE), or say "not"
        of that fitting word.

        Parameters
        ----------
        found : match
            A match of a pattern of _LIGAND_PLACES that has a code.

        Returns
        -------
        bool
        """
        start, code_start = found.start(), found.start("code")
        fit = _FIT_BEFORE_CODE.search(
            self.lower,
            max(0, code_start - _FIT_BEFORE_CODE_LOOK_BACK), code_start)
        first = min(start, fit.start()) if fit else start
        for place in sorted(set((first, start))):
            if advice_words.rejected_at(
                    self.lower, place, _CODE_IN_A_LIST):
                return True
        return bool(fit and advice_words.denied_before(self.lower[
            max(0, fit.start() - advice_words.REJECTION_LOOK_BACK)
            :fit.start()]))

    def declines(self, found):
        """Say whether the advice declines the code of a place of
        _LIGAND_PLACES: the words before it reject what is fitted
        there (rejects_place), and nothing more is said of the code
        after it (_NOTHING_MORE).

        Parameters
        ----------
        found : match
            A match of a pattern of _LIGAND_PLACES that has a code.

        Returns
        -------
        bool
        """
        return bool(
            _NOTHING_MORE.match(self.lower, found.end("code"))
            and self.rejects_place(found))


    def declines_after_any(self, found, declined):
        """Say whether the advice declines the code of which the
        word "any" at a place is the article ("we cannot fit any
        GDP ligand", "never place any ligand GDP").

        Parameters
        ----------
        found : match
            A match of a pattern of _LIGAND_PLACES whose code is a
            word of _NO_CODE_BUT_MAY_BEGIN_A_FILE.
        declined : set of int
            Where the codes start that the places of the patterns
            decline.

        Returns
        -------
        bool
            True if a code stands right after the word, with
            "ligand" between them or without, and its own place
            declines it, or the words before this place reject
            what is fitted here (rejects_place) and nothing more is
            said of the code (_NOTHING_MORE).  Not for a word that
            is no code after it ("do not fit any ligands").
        """
        after = _CODE_AFTER_ANY.match(self.lower, found.end("code"))
        if not after or (after.group("code").upper()
                         in advice_words.NOT_A_LIGAND_CODE):
            return False
        return bool(
            after.start("code") in declined
            or (self.rejects_place(found)
                and _NOTHING_MORE.match(self.lower, after.end("code"))))


def _ligand_named_in_advice(user_advice, ligand_files):
    """What the advice names as the ligand to fit, for the BUILD step
    of phenix.ligandfit where no ligand was chosen: (file, None) for
    a ligand file of the session, (None, code) for a three-character
    residue code, (None, None) for nothing.

    The patterns of _LIGAND_PLACES are tried in their order, each
    from the start of the text.  The first place of a pattern that
    has a code decides for the pattern, and a later place is looked
    at only if that one is declined:

    1. a place of the pattern without a code (a quote, a path)
       names the ligand if a file of ligand_files is named there
       (_ligand_file_named_at); else the next place is looked at:
       only a file of the session is taken there, never a word.
       No file is looked for where the name would begin with a
       word of advice_words.NOT_A_LIGAND_CODE ("fit PDB.pdb"),
       as it never was;
    2. a place whose code the advice declines at this place or at
       another (_LigandAdvice.declines: "Do not fit ADP. Fit ATP."
       names ATP; "do not fit the ligand ADP into the map" names
       nothing) is passed over, and the next place is looked at;
    3. a code that is a word of advice_words.NOT_A_LIGAND_CODE
       ("fit the map") ends the pattern: an ordinary word of three
       letters after a later fitting word ("... place one copy")
       is not taken for the ligand;
    4. else a file of ligand_files that is named there is the
       ligand (not after a word that may decline);
    5. else the code is the ligand, unless it is a word of
       _NO_CODE_BUT_MAY_BEGIN_A_FILE ("any"), which ends the
       pattern, but where it stands before a code that the advice
       declines ("We cannot fit any GDP ligand. Fit ATP." names
       ATP): that place is passed over, as the place of a
       declined code is."""
    if not isinstance(user_advice, str) or not user_advice:
        return None, None
    advice = _LigandAdvice(user_advice)
    places = [list(pattern.finditer(user_advice))
              for pattern in _LIGAND_PLACES]
    # A code that one place declines is declined at every place
    # ("do not fit the ligand ADP into the map" names ADP twice).
    # A word that is no code is no declined code: it ends its
    # pattern below, also where it is rejected ("Do not fit the
    # map. Place one copy." names nothing).
    declined = set(
        found.start("code") for of_pattern in places
        for found in of_pattern
        if found.groupdict().get("code")
        and (found.group("code").upper()
             not in advice_words.NOT_A_LIGAND_CODE)
        and advice.declines(found))
    for of_pattern in places:
        for found in of_pattern:
            code = (found.groupdict().get("code") or "").upper()
            if not code:
                word = _CODE_AT.match(user_advice, found.end())
                if word and (word.group("code").upper()
                             in advice_words.NOT_A_LIGAND_CODE):
                    continue
                named = _ligand_file_named_at(
                    advice, found.end(), ligand_files)
                if named:
                    return named, None
                continue
            if found.start("code") in declined:
                continue
            if code in advice_words.NOT_A_LIGAND_CODE:
                break
            named = _ligand_file_named_at(
                advice, found.start("code"), ligand_files)
            if named:
                return named, None
            if code in _NO_CODE_BUT_MAY_BEGIN_A_FILE:
                if advice.declines_after_any(found, declined):
                    continue
                break
            return None, code
    return None, None


def _ligand_file_named_at(user_advice, start, ligand_files):
    """The ligand file whose name stands at start in the advice, or
    None.

    start is a place at which the advice may name the ligand of
    phenix.ligandfit (_ligand_named_in_advice): where a residue code
    was found ("fit ATP"), which may be the beginning of the name of
    a file ("fit ATP.pdb", "fit lig/ATP.pdb"), or what stands after
    a fitting word ("fit "ATP.pdb"", "fit /w/ATP.pdb").  A file is
    named only if it is a file of ligand_files (the files known to
    be ligands): the text at start is the name of the
    file (with a dot in it), or that name with folders of its path
    before it, or its whole path, and the name ends there
    (_NAME_ENDS: "ATP.pdb_old" and "ATP.pdb.gz" are not ATP.pdb).
    No file is named where a word that may decline stands before
    the place in its clause (_LigandAdvice.declined_before: "we
    should not fit ATP.pdb; fit ATP instead").  user_advice is the
    advice or, from _ligand_named_in_advice, the _LigandAdvice made
    of it once.  The names are compared as written
    first, then without regard to case; "\\" and "/" are the same.
    Of several files that are named so, the last listed is taken
    (the most recent, as elsewhere)."""
    if not ligand_files:
        return None
    if isinstance(user_advice, _LigandAdvice):
        advice = user_advice
    elif isinstance(user_advice, str):
        advice = _LigandAdvice(user_advice)
    else:
        return None
    if advice.declined_before(start):
        return None
    text = advice.slashes
    for as_written in (True, False):
        named = None
        for f in ligand_files:
            parts = f.replace("\\", "/").split("/")
            if "." not in parts[-1]:
                continue
            for i in range(len(parts)):
                if i and not parts[i]:
                    continue
                name = "/".join(parts[i:])
                found = text[start:start + len(name)]
                if ((found == name if as_written
                     else found.lower() == name.lower())
                        and _NAME_ENDS.match(
                            text, start + len(name))):
                    named = f
                    break
        if named:
            return named
    return None


def build(state):
    """
    Node C: Build Command from Intent using Templates.

    This is 100% deterministic - no LLM involved.
    The template builder guarantees correct syntax.

    Applies Tier 2 defaults from workflow_state and logs any overrides.

    Delegates to _build_with_new_builder() (the unified CommandBuilder).
    """
    # The sentences of an earlier build of this cycle go
    state = _builder_notes_to_warnings(state, None)
    # Early exit: upstream node already decided to stop
    if state.get("stop"):
        return state

    # Unified builder is the only build path.  The legacy
    # USE_NEW_COMMAND_BUILDER=False scaffolding — including its parallel
    # generate_rfree_flags injection — has been removed; the R-free generate
    # decision now lives solely in command_builder._input_mtz_rfree_state.
    return _build_with_new_builder(state)


# =============================================================================
# NODE: VALIDATE
# =============================================================================

def validate(state):
    """
    Node D: Validate command before execution.

    Checks:
    1. Command is not empty
    2. Program is valid for current workflow state (STRICT)
    2a. think_file_overrides paths exist in available_files (P1B)
    3. Referenced files exist in available_files
    4. Command is not a duplicate of previous cycle
    """
    # Early exit: upstream node already decided to stop
    if state.get("stop"):
        return state

    command = state.get("command", "")

    if not command:
        # Already has validation_error from Build
        return _increment_attempt(state)

    if command == "STOP":
        return {**state, "validation_error": None}

    intent = state.get("intent", {})
    chosen_program = intent.get("program")

    # === 1. WORKFLOW STATE VALIDATION (STRICT) ===
    # Exempt prerequisite programs (e.g., mtriage run to get resolution for RSR)
    is_prerequisite = bool(state.get("prerequisite_for"))
    workflow_state = state.get("workflow_state", {})

    if workflow_state and chosen_program and not is_prerequisite:
        is_valid, error = validate_program_choice(chosen_program, workflow_state)
        if not is_valid:
            state = _log(state, "VALIDATE: WORKFLOW VIOLATION - %s" % error)
            state = {**state, "validation_error": error}
            return _increment_attempt(state)
    elif is_prerequisite:
        state = _log(state, "VALIDATE: Skipping workflow check for prerequisite %s (needed for %s)" % (
            chosen_program, state.get("prerequisite_for")))

    # === 2. FILE VALIDATION ===
    # On the server, we only have the file list passed from client - no filesystem access
    # So we check that referenced files are in available_files (by path or basename)
    available_files = state.get("available_files", [])
    available_set = set(available_files)
    available_basenames = {os.path.basename(f): f for f in available_set}

    # === 2a. FILE OVERRIDE VALIDATION (P1B) ===
    # If THINK suggested file_overrides, verify the paths exist before BUILD
    # consumes them.  An unresolvable override is cleared from state and the
    # cycle retried with a hint so THINK can self-correct.
    _think_overrides = state.get("think_file_overrides") or {}
    if _think_overrides:
        _bad_overrides = {}
        for _cat, _path in _think_overrides.items():
            if not _path:
                continue
            # Normalise to a list the same way BUILD does
            _paths = _path if isinstance(_path, list) else [_path]
            for _p in _paths:
                _bn = os.path.basename(_p)
                if _p not in available_set and _bn not in available_basenames:
                    _bad_overrides[_cat] = _p
                    break  # one bad path per category is enough to flag it
        if _bad_overrides:
            _detail = "; ".join(
                "category '%s' -> '%s'" % (c, p)
                for c, p in sorted(_bad_overrides.items())
            )
            error = (
                "THINK suggested file_override(s) not found in available_files: "
                "%s. Verify the path is correct and the file has been produced "
                "by a previous step." % _detail
            )
            state = _log(state, "VALIDATE: FILE OVERRIDE ERROR - %s" % error)
            # Clear the bad overrides so BUILD does not use them on fallback
            state = {**state, "think_file_overrides": {}, "validation_error": error}
            return _increment_attempt(state)

    # Debug: log file counts for troubleshooting
    state = _log(state, "VALIDATE: Checking against %d available files" % len(available_files))

    # Extract filenames from command, excluding output file arguments
    # Output flags like output.file_name=X.pdb, output.prefix=X are NEW files
    # that don't exist yet, not input files that need to be available.
    # First, strip output arguments from the command before extracting files
    output_pattern = r'output\.\w+=\S+'
    command_for_validation = re.sub(output_pattern, '', command)

    # C7: Strip shell quotes before filename extraction so that quoted paths
    # (e.g. '/data/My Files/model.pdb') are findable by basename matching.
    # We replace quote chars with spaces to avoid fusing adjacent tokens.
    command_for_validation = command_for_validation.replace("'", " ").replace('"', " ")

    # (the pattern command_builder.read_whole_from_command reads a path by)
    try:
        from libtbx.langchain.agent.command_builder import VALIDATED_FILE_NAME
    except ImportError:
        from agent.command_builder import VALIDATED_FILE_NAME
    referenced_files = VALIDATED_FILE_NAME.findall(command_for_validation)

    missing = []
    for f in referenced_files:
        basename = os.path.basename(f)

        # Check if file is available (by exact path OR by basename)
        if f in available_set:
            # Exact path match - OK
            continue
        elif basename in available_basenames:
            # Basename match - OK (paths may differ between client/server)
            continue
        else:
            # Neither path nor basename found
            missing.append(f)

    if missing:
        error = "Files not found in available_files: %s" % ", ".join(missing)
        state = _log(state, "VALIDATE: FILE ERROR - %s" % error)
        state = {**state, "validation_error": error}
        return _increment_attempt(state)

    # === 3. DUPLICATE CHECK (Fix 5, v115) ===
    # Parameter-aware duplicate detection.
    #
    # Changes from original:
    # a) Only check last 5 cycles (stale duplicates irrelevant)
    # b) Log which cycle matched (fix the ? in diagnostics)
    # c) If exactly ONE matching cycle FAILED and LLM has
    #    different strategy intent → allow a retry.  If TWO+
    #    matching cycles failed → block (LLM stuck in loop).
    #    If matching cycle SUCCEEDED → always block.

    intent = state.get("intent", {})
    llm_strategy = intent.get("strategy", {}) or {}

    # Check recent history (last 5 cycles)
    recent = [h for h in state.get("history", [])
              if isinstance(h, dict)][-5:]

    # Find ALL cycles that match this command
    matching = []
    for hist in recent:
        prev_command = hist.get("command", "")
        if prev_command and prev_command == command:
            prev_cycle = hist.get("cycle_number")
            if prev_cycle is None:
                all_hist = state.get("history", [])
                try:
                    idx = all_hist.index(hist)
                    prev_cycle = idx + 1
                except ValueError:
                    prev_cycle = "?"
            prev_result = (
              hist.get("result")
              or hist.get("status") or "")
            prev_ok = str(prev_result).startswith(
              "SUCCESS")
            matching.append(
              (prev_cycle, prev_ok))

    if matching:
        # Any successful match → always block
        success_cycles = [
          c for c, ok in matching if ok]
        if success_cycles:
            error = (
              "Duplicate of successful cycle %s"
              % success_cycles[-1])
            state = _log(state,
              "VALIDATE: DUPLICATE - %s" % error)
            state = {**state,
              "validation_error": error}
            return _increment_attempt(state)

        # All matches are failures.  Allow ONE retry
        # if the LLM intended different params (stripped
        # by PHIL validation).  Block on 2+ matches.
        if len(matching) == 1 and llm_strategy:
            fail_cycle = matching[0][0]
            new_params = [
              k for k in llm_strategy
              if k not in command
              and k not in ("output_prefix",
                            "output_name")]
            if new_params:
                state = _log(state,
                  "VALIDATE: Command matches failed "
                  "cycle %s but LLM intended extra "
                  "params: %s — allowing retry "
                  "(Fix 5)" % (
                    fail_cycle, new_params[:3]))
            else:
                error = (
                  "Duplicate of failed cycle %s"
                  % fail_cycle)
                state = _log(state,
                  "VALIDATE: DUPLICATE - %s" % error)
                state = {**state,
                  "validation_error": error}
                return _increment_attempt(state)
        elif len(matching) >= 2:
            cycles = [str(c) for c, _ in matching]
            error = (
              "Duplicate — same command failed in "
              "cycles %s" % ", ".join(cycles))
            state = _log(state,
              "VALIDATE: DUPLICATE - %s" % error)
            state = {**state,
              "validation_error": error}
            return _increment_attempt(state)

    state = _log(state, "VALIDATE: Passed")
    return {**state, "validation_error": None}


# =============================================================================
# NODE: FALLBACK
# =============================================================================

def _fallback_with_new_builder(state):
    """
    Fallback using the new unified CommandBuilder.

    Simpler implementation that delegates to CommandBuilder.
    """
    state = _log(state, "FALLBACK: Using mechanical auto-selection (new builder)")

    # Get CommandBuilder and CommandContext
    CommandBuilder, CommandContext = _get_command_builder()

    # Get previous commands to avoid duplicates.
    # Fallback is conservative: block ANY repeated command
    # (both success and failure).  The validate() node has
    # the nuanced Fix 5 logic for parameter-aware bypass.
    # Fallback should try DIFFERENT programs, not retry.
    previous_commands = set()
    for hist in state.get("history", []):
        if isinstance(hist, dict) and hist.get("command"):
            previous_commands.add(hist["command"])

    # Use workflow state to get valid programs
    workflow_state = state.get("workflow_state", {})
    valid_programs = workflow_state.get("valid_programs", [])

    # Filter out STOP unless it's the only option
    runnable = [p for p in valid_programs if p != "STOP"]

    if not runnable:
        state = _log(state, "FALLBACK: No valid programs, stopping")
        return {
            **state,
            "command": "STOP",
            "stop": True,
            "stop_reason": "no_valid_programs",
            "validation_error": None,
            "fallback_used": True
        }

    # Respect start_with_program directive - prioritize it
    directives = state.get("directives", {})
    stop_cond = directives.get("stop_conditions", {})
    start_with = stop_cond.get("start_with_program")
    if start_with and start_with in runnable:
        # Move start_with_program to front of list
        runnable = [start_with] + [p for p in runnable if p != start_with]
        state = _log(state, "FALLBACK: Prioritizing start_with_program: %s" % start_with)

    # Get available files
    available_files = list(state.get("available_files", []))
    session_info = state.get("session_info", {})

    # Diagnostic: log available files and best_files for debugging build failures
    pdb_cif_files = [os.path.basename(f) for f in available_files
                     if f.lower().endswith(('.pdb', '.cif'))]
    state = _log(state, "FALLBACK: %d available files (%d .pdb/.cif: %s)" % (
        len(available_files), len(pdb_cif_files), ", ".join(pdb_cif_files[:10])))
    best = session_info.get("best_files", {})
    if best:
        best_summary = ", ".join("%s=%s" % (k, os.path.basename(v) if isinstance(v, str) else v)
                                 for k, v in best.items() if v)
        state = _log(state, "FALLBACK: best_files = {%s}" % best_summary)

    # Create CommandContext (no LLM hints - pure rule-based)
    # Use a real log function that captures diagnostics, not lambda: None
    fallback_build_logs = []
    def _fallback_log(msg):
        fallback_build_logs.append(msg)

    _ws_res = workflow_state.get(
        "resolution")  # from xtriage/mtriage
    context = CommandContext(
        cycle_number=state.get("cycle_number", 1),
        experiment_type=session_info.get("experiment_type", ""),
        resolution=state.get("session_resolution") or _ws_res,
        best_files=session_info.get("best_files", {}),
        rfree_mtz=session_info.get("rfree_mtz"),
        categorized_files=workflow_state.get("categorized_files", {}),
        workflow_state=workflow_state.get("state", ""),
        history=state.get("history", []),
        llm_files=None,  # No LLM hints
        llm_strategy=None,  # No LLM hints
        mtz_rfree_map=_rfree_map_for_builder(
            session_info, state.get("history", []),
            state.get("available_files", []),
            state.get("names_of_several_files")),
        directives=state.get("directives", {}),
        log=_fallback_log,
        files_local=state.get("files_local", True),
        client_capabilities=session_info.get("client_capabilities", []),
    )

    builder = CommandBuilder()

    # Try each valid program until one works without duplicating
    build_failures = {}  # Track why each program failed to build
    for program in runnable:
        fallback_build_logs.clear()
        cmd = builder.build(program, available_files, context)

        # Apply parameter fixes as safety net
        if cmd:
            try:
                from libtbx.langchain.agent.planner import fix_program_parameters
                cmd = fix_program_parameters(cmd, program)
            except ImportError:
                try:
                    from agent.planner import fix_program_parameters
                    cmd = fix_program_parameters(cmd, program)
                except ImportError:
                    pass

        # Apply post-processing (sanitize, inject user params, crystal symmetry)
        if cmd:
            try:
                try:
                    from libtbx.langchain.agent.command_postprocessor import postprocess_command
                except ImportError:
                    from agent.command_postprocessor import postprocess_command
                directives = state.get("directives", {})
                user_advice = state.get("user_advice", "")
                all_bad = state.get("bad_inject_params", {})
                bad_set = set(all_bad.get(program, []))
                cmd, _fb_injected = postprocess_command(
                    cmd, program_name=program, directives=directives,
                    user_advice=user_advice, bad_inject_params=bad_set,
                    log=lambda msg: None, return_injected=True)
                cmd, _fb_injected = builder.without_removed_settings(
                    cmd, _fb_injected)
                state["last_injected_params"] = _fb_injected
            except ImportError:
                pass  # Module not available
            except Exception:
                pass  # Non-fatal during shadow mode

        if cmd and cmd not in previous_commands:
            state = _log(state, "FALLBACK: Built command for %s" % program)
            state = _builder_notes_to_warnings(state, builder)

            # Update reasoning if fallback chose a different program than planned
            original_program = state.get("intent", {}).get("program", "")
            original_reasoning = state.get("intent", {}).get("reasoning", "")
            if original_program and original_program != program and original_program != "STOP":
                prev_attempts = state.get("previous_attempts", [])
                errors = [a.get("error", "") for a in prev_attempts if a.get("error")]
                error_summary = "; ".join(errors[:2]) if errors else "build failed"
                # Also check build_failures for the original program's diagnostics
                orig_failure = build_failures.get(original_program, "")
                if orig_failure and orig_failure not in error_summary:
                    error_summary = "%s; %s" % (error_summary, orig_failure) if error_summary else orig_failure
                fallback_reasoning = (
                    "Fallback: %s could not be built (%s). "
                    "Running %s instead as next available program."
                ) % (original_program, error_summary, program)
            else:
                fallback_reasoning = original_reasoning

            return {
                **state,
                "command": cmd,
                "program": program,
                "intent": {
                    **(state.get("intent") or {}),
                    "program": program,
                    "reasoning": fallback_reasoning,
                },
                "validation_error": None,
                "fallback_used": True
            }
        elif cmd:
            state = _log(state, "FALLBACK: %s would duplicate, trying next" % program)
            build_failures[program] = "duplicate"
        else:
            # Build failed - check if a prerequisite was identified
            prereq_program, prereq_reason = builder.get_prerequisite()

            # Capture the specific missing slots for diagnostics
            missing_slots = getattr(builder, '_last_missing_slots', None)
            if missing_slots:
                build_failures[program] = "missing inputs: %s" % ", ".join(missing_slots)
                state = _log(state, "FALLBACK: %s failed to build (missing: %s)" % (
                    program, ", ".join(missing_slots)))
            else:
                build_failures[program] = "build failed"

            # Propagate build logs to state debug_log for diagnostics
            for blog in fallback_build_logs:
                state = _log(state, "FALLBACK_BUILD[%s]: %s" % (
                    program.replace("phenix.", ""), blog))

            if prereq_program:
                state = _log(state, "FALLBACK: %s needs prerequisite %s (%s)" % (
                    program, prereq_program, prereq_reason))

                # Check skip_programs
                skip_programs = directives.get("workflow_preferences", {}).get("skip_programs", [])
                skip_normalized = [p.replace("phenix.", "") for p in skip_programs]
                prereq_normalized = prereq_program.replace("phenix.", "")

                if prereq_normalized not in skip_normalized:
                    # Try building the prerequisite with fresh builder
                    prereq_builder = CommandBuilder()
                    prereq_cmd = prereq_builder.build(prereq_program, available_files, context)
                    if prereq_cmd and prereq_cmd not in previous_commands:
                        state = _log(state, "FALLBACK: Running prerequisite %s for %s" % (
                            prereq_program, program))
                        return {
                            **state,
                            "command": prereq_cmd,
                            "program": prereq_program,
                            "intent": {
                                **(state.get("intent") or {}),
                                "program": prereq_program,
                                "reasoning": (
                                    "Prerequisite: %s requires %s. "
                                    "Running %s first to obtain it. "
                                    "%s will run on the next cycle."
                                ) % (program, prereq_reason.lower(), prereq_program, program),
                                "original_program": program,
                            },
                            "prerequisite_for": program,
                            "validation_error": None,
                            "fallback_used": True
                        }
                    else:
                        state = _log(state, "FALLBACK: Prerequisite %s also failed to build" % prereq_program)
                else:
                    state = _log(state, "FALLBACK: Prerequisite %s is in skip_programs" % prereq_program)

            state = _log(state, "FALLBACK: %s failed to build, trying next" % program)

    # Last resort - stop with diagnostic info
    # Distinguish between "all duplicates" and "can't build anything"
    n_duplicates = sum(1 for v in build_failures.values() if v == "duplicate")
    n_build_fails = sum(1 for v in build_failures.values() if v != "duplicate")

    if n_build_fails > 0 and n_duplicates == 0:
        stop_reason = "cannot_build_any_program"
        diag_msg = "FALLBACK: Cannot build any program. Failures: %s" % (
            "; ".join("%s: %s" % (k, v) for k, v in build_failures.items()))
    elif n_build_fails > 0:
        stop_reason = "build_failures_and_duplicates"
        diag_msg = "FALLBACK: Some programs can't be built, rest are duplicates. Details: %s" % (
            "; ".join("%s: %s" % (k, v) for k, v in build_failures.items()))
    else:
        stop_reason = "all_commands_duplicate"
        diag_msg = "FALLBACK: Cannot find non-duplicate command, stopping"

    state = _log(state, diag_msg)
    return {
        **state,
        "command": "STOP",
        "stop": True,
        "stop_reason": stop_reason,
        "abort_message": diag_msg,
        "validation_error": None,
        "fallback_used": True
    }


def fallback(state):
    """
    Node E: Mechanical Fallback.

    Used when LLM fails 3 times. Uses workflow state to pick
    a valid program, then auto-selects files.

    Handles duplicate avoidance by:
    1. Checking previous commands in history
    2. Checking recently run programs (not just commands)
    3. Trying alternative programs if first choice would duplicate
    4. For refine, preferring output files from previous cycles

    Delegates to _fallback_with_new_builder() (the unified CommandBuilder).
    """
    # The sentences of an earlier build of this cycle go
    state = _builder_notes_to_warnings(state, None)
    # Early exit: upstream node already decided to stop
    if state.get("stop"):
        return state

    # Unified builder is the only fallback path; the legacy
    # USE_NEW_COMMAND_BUILDER=False mechanical-selection body has been removed.
    return _fallback_with_new_builder(state)


# =============================================================================
# NODE: OUTPUT
# =============================================================================

def output_node(state):
    """
    Final node: Prepare response for client.

    Adds final debug message and ensures all RESPONSE_FIELDS exist
    with safe defaults so the client never gets KeyError.
    """
    if state.get("stop"):
        state = _log(state, "OUTPUT: Workflow stopped - %s" % state.get("stop_reason", "unknown"))
        # no command is run: what a build said about one goes
        state = _builder_notes_to_warnings(state, None)
    elif state.get("fallback_used"):
        state = _log(state, "OUTPUT: Used fallback command")
    else:
        state = _log(state, "OUTPUT: Normal completion")

    # Ensure all response fields exist with safe defaults.
    # The client uses .get() / getattr() on all of these, so missing fields
    # won't crash — but guaranteeing them makes the contract explicit.
    _defaults = {
        "warnings":        [],
        "debug_log":       [],
        "events":          [],
        "stop_reason":     None,
        "abort_message":   None,
        "red_flag_issues": [],
    }
    for key, default in _defaults.items():
        if key not in state:
            state = {**state, key: default}

    return state
