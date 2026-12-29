"""
Error Analyzer - Automatic Recovery from Recoverable Errors.

This module detects structured errors in PHENIX log output and determines
appropriate recovery strategies. It enables the agent to automatically
recover from certain well-defined error conditions without user intervention.

Currently supported errors:
- ambiguous_data_labels: Multiple data arrays in MTZ file

Usage:
    from libtbx.langchain.agent.error_analyzer import ErrorAnalyzer

    analyzer = ErrorAnalyzer()
    recovery = analyzer.analyze(
        log_text="...",
        program="phenix.autosol",
        context={"project_advice": "MRSAD phasing"},
        session=session
    )

    if recovery:
        # recovery.flags contains the fix
        # recovery.retry_program is the program to re-run
        session.set_recovery_strategy(
            recovery.affected_file,
            recovery.flags,
            recovery.retry_program,
            recovery.reason
        )
        session.data["force_retry_program"] = recovery.retry_program

Design Principles:
1. Extract parameter names from error messages (don't hardcode)
2. Use context (program type, project advice) to make smart selections
3. Track retries to prevent infinite loops
4. Key recovery strategies by filename to avoid cross-contamination
"""

from __future__ import absolute_import, division, print_function

import os
import re
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Any, Tuple

# Silence unused import warnings (these are used in type hints)
assert Optional is not None
assert Any is not None
assert Tuple is not None

try:
    from libtbx.langchain.agent.raw_advice_scanner import without_file_names
except ImportError:
    from agent.raw_advice_scanner import without_file_names

# YAML loading - use same pattern as other knowledge files
try:
    import yaml
except ImportError:
    yaml = None


# =============================================================================
# DATA CLASSES
# =============================================================================

@dataclass
class ErrorRecovery:
    """
    Information needed to recover from an error.

    Attributes:
        error_type: Type of error (e.g., "ambiguous_data_labels")
        affected_file: Path to the file causing the error
        flags: Dict of parameter flags to add to command.  For a file
            with merged and anomalous arrays it can also hold the label
            parameters of other programs (_resolve_ambiguous_labels).
        reason: Human-readable explanation of the recovery
        retry_program: Program to force-retry
        selected_choice: The option that was selected for the retry
        all_choices: All available options
        selected_label: The main label extracted (e.g., "FTOXD3"), which
            is stored for the other programs that read the file.  It
            can name another array than selected_choice when a
            program of anomalous_when_present is retried
            (_resolve_ambiguous_labels).
        selected_label_pair: The full label pair (e.g., "FTOXD3,SIGFTOXD3")
        strip_flags: List of flag-name prefixes to REMOVE from the
            retry command (v119.H17).  Used by ``strip_parameter``-
            resolution errors (e.g., missing_phib_input_map_file,
            rfree_flags_mismatch).  Each entry is a parameter name
            like "map_file" or "xray_data.r_free_flags.generate";
            the executor matches "<name>=<value>" in the retry
            command and removes it.  See PATCH_NOTES_H17 for the
            executor-side regex contract (must handle quoted values
            with spaces AND PHIL-style spacing around the equals).
    """
    error_type: str
    affected_file: str
    flags: Dict[str, str]
    reason: str
    retry_program: str
    selected_choice: str
    all_choices: List[str] = field(default_factory=list)
    selected_label: str = ""
    selected_label_pair: str = ""
    strip_flags: List[str] = field(default_factory=list)


# =============================================================================
# ERROR ANALYZER
# =============================================================================

# The workflow preferences (directives taken from the user's advice)
# that say experimental phasing is wanted, and so anomalous data.
PHASING_PREFERENCES = ("use_experimental_phasing", "use_mr_sad")

# The first program that reads the data of an X-ray session: the choice
# of a data array before a run is made for it.
FIRST_DATA_PROGRAM = "phenix.xtriage"
# the error of recoverable_errors.yaml that the choice before a run
# answers
EARLY_CHOICE_ERROR = "ambiguous_data_labels"


class ErrorAnalyzer:
    """
    Analyzes program errors and determines recovery strategies.

    This class:
    1. Detects recoverable errors in log output
    2. Extracts structured information (choices, keywords)
    3. Applies context-aware resolution logic
    4. Tracks retry attempts to prevent infinite loops

    Configuration is loaded from knowledge/recoverable_errors.yaml.
    """

    def __init__(self):
        """Initialize with configuration from YAML."""
        self._config = self._load_config()
        self._label_patterns = self._config.get("label_patterns", {})
        self._program_prefs = self._config.get("program_data_preferences", {})
        self._context_keywords = self._config.get("context_keywords", {})

    def _load_config(self) -> dict:
        """Load recoverable errors configuration from YAML."""
        if yaml is None:
            print("Warning: PyYAML not available, error recovery disabled")
            return {}

        # Find the knowledge directory
        this_dir = os.path.dirname(os.path.abspath(__file__))

        # Try parent/knowledge (agent/ -> knowledge/)
        knowledge_dir = os.path.join(os.path.dirname(this_dir), "knowledge")
        yaml_path = os.path.join(knowledge_dir, "recoverable_errors.yaml")

        if not os.path.exists(yaml_path):
            # Try sibling directory
            yaml_path = os.path.join(this_dir, "..", "knowledge", "recoverable_errors.yaml")
            yaml_path = os.path.normpath(yaml_path)

        if not os.path.exists(yaml_path):
            print(f"Warning: recoverable_errors.yaml not found")
            return {}

        try:
            with open(yaml_path, 'r', encoding='utf-8') as f:
                return yaml.safe_load(f) or {}
        except Exception as e:
            print(f"Warning: Could not load recoverable_errors.yaml: {e}")
            return {}

    # =========================================================================
    # MAIN API
    # =========================================================================

    def analyze(self, log_text: str, program: str,
                context: Dict[str, Any], session,
                full_log: Optional[str] = None) -> Optional[ErrorRecovery]:
        """
        Analyze log text for recoverable errors.

        This is the main entry point for error analysis. It:
        1. Detects the error type (if any)
        2. Checks retry limits
        3. Extracts structured information
        4. Determines recovery strategy
        5. Updates retry tracking

        Args:
            log_text: Full log/error text from the failed program
            program: Program name that failed (e.g., "phenix.autosol")
            context: Dict containing:
                - project_advice: User's project description (the
                  client gives the language model's rewrite of it;
                  the user's own words, session.data["raw_advice"],
                  are read in its place when the session has them,
                  and the session's directives: _with_users_request)
                - history: List of previous cycle records
                - experiment_type: "xray", "cryoem", "sad", etc.
            session: Session object for tracking retries
            full_log: The command's whole log, if available.  The
                choices of an ambiguous_data_labels error are read from it
                when log_text has none or is cut in its list; the file
                of an add_parameters
                error is always read from it.  The error type is
                never detected from it.

        Returns:
            ErrorRecovery if a recovery is possible, None otherwise
        """
        if not log_text:
            return None
        context = self._with_users_request(context, session)

        # 1. Detect error type
        error_type = self._detect_error_type(log_text)
        if not error_type:
            return None

        # 2. Check retry limits
        can_retry, limit_reason = self._check_retry_limits(session, error_type)
        if not can_retry:
            self._log_max_retries(error_type, limit_reason)
            return None

        # 3. Extract structured information
        #
        # DETECT on log_text, EXTRACT from full_log.  They differ:
        # ai_agent passes result_text -- the error truncated to 500
        # characters -- as log_text, and some extractions need a line
        # that sits OUTSIDE that window.
        #
        # autobuild_hl_without_phib is file-keyed and reads the offending
        # MTZ from "Getting column labels from <X> for input data file".
        # On a real run that line sat 182 characters BEFORE the error
        # block begins, so it was never inside the 500-character window;
        # _resolve_add_parameters then correctly declined (it will not
        # fire a recovery whose flag would key to "") and the recovery
        # could never run at all.
        #
        # Why not simply pass the whole log as log_text: detection would
        # see it too, and rfree_flags_missing's pattern "No array of
        # R-free flags found" appears as an INFORMATIONAL line in polder
        # logs that SUCCEED.  A polder failure for an unrelated reason
        # would then be offered force_retry phenix.refine -- a wrong
        # recovery that this split avoids.  Detection keeps the error
        # text; only extraction gets the wider context.
        #
        # Without full_log only log_text is read, so existing callers
        # are unaffected.
        error_info = self._extract_error_info(
            log_text, error_type, full_log=full_log)
        if not error_info:
            return None

        # 4. Determine recovery strategy
        recovery = self._determine_recovery(error_type, error_info, program, context)

        # 5. Update retry tracking in session
        if recovery and session:
            self._update_retry_tracking(
                session,
                error_type,
                recovery.affected_file,
                recovery.selected_choice
            )

        return recovery

    def get_suggestion(self, log_text: str, program: str) -> Optional[str]:
        """
        Get a human-readable suggestion without attempting recovery.

        Used when auto_recovery=False to inform the user what could be done.

        Args:
            log_text: Log/error text
            program: Program that failed

        Returns:
            Human-readable suggestion string, or None
        """
        error_type = self._detect_error_type(log_text)
        if not error_type:
            return None

        error_info = self._extract_error_info(log_text, error_type)
        if not error_info:
            return None

        # Generate suggestion text based on error type
        if error_type == "ambiguous_data_labels":
            keyword = error_info.get("keyword", "obs_labels")
            choices = error_info.get("choices", [])
            if choices:
                # Show first few choices
                choices_preview = choices[:3]
                choices_str = ", ".join(
                    self._extract_main_label(c) for c in choices_preview
                )
                if len(choices) > 3:
                    choices_str += ", ..."
                return (
                    f"Ambiguous data labels detected. "
                    f"Add {keyword}=\"YOUR_CHOICE\" to the command, "
                    f"where YOUR_CHOICE is one of: {choices_str}"
                )

        return None

    def _with_users_request(self, context, session):
        """
        Return the context with the user's own request, as the session
        has it, for the decision whether anomalous data are wanted.

        The client gives project_advice as the language model's rewrite
        of the advice.  The rewrite follows a form ("Heavy atom type:
        Not applicable", "Number of expected sites: ...") and adds its
        own wording ("any other phasing step"), so the keywords that
        mean "anomalous data are wanted" are found in it for a plain
        refinement.  Two things of the session are used:

        - raw_advice, what the user wrote (with a README, if one was
          read): it takes the place of project_advice;
        - the directives taken from the advice: a workflow preference
          of PHASING_PREFERENCES sets experimental_phasing_requested.
          (An atom type among the directives is no such sign: the
          rule-based extractor sets one for any mention of zinc, iron
          or sulfur.)

        Parameters
        ----------
        context : dict or None
            The caller's context; it is not changed.
        session : object or None
            The session; its ``data`` may hold ``raw_advice`` and
            ``directives``.

        Returns
        -------
        dict or None
            A copy of the context with what was found; the context
            itself if the session has neither.
        """
        data = getattr(session, "data", None)
        if not isinstance(data, dict):
            return context
        found = {}
        raw = data.get("raw_advice")
        if isinstance(raw, str) and raw.strip():
            found["project_advice"] = raw
        directives = data.get("directives")
        preferences = (directives.get("workflow_preferences")
                       if isinstance(directives, dict) else None)
        if isinstance(preferences, dict) and any(
                preferences.get(key) for key in PHASING_PREFERENCES):
            found["experimental_phasing_requested"] = True
        return dict(context or {}, **found) if found else context

    # =========================================================================
    # DETECTION
    # =========================================================================

    def _detect_error_type(self, log_text: str) -> Optional[str]:
        """
        Detect which recoverable error type (if any) is present.

        Searches log text for patterns defined in the YAML config.
        Returns the first matching error type.
        """
        errors = self._config.get("errors", {})

        for error_type, error_def in errors.items():
            patterns = error_def.get("detection_patterns", [])
            for pattern in patterns:
                try:
                    # Use DOTALL so .* matches newlines (for multi-line patterns)
                    if re.search(pattern, log_text, re.IGNORECASE | re.DOTALL):
                        return error_type
                except re.error:
                    # Invalid regex pattern in config
                    continue

        return None

    # =========================================================================
    # EXTRACTION
    # =========================================================================

    def _extract_error_info(self, log_text: str,
                            error_type: str,
                            full_log: Optional[str] = None) -> Optional[Dict[str, Any]]:
        """
        Extract structured information from error message.

        Dispatches to error-type-specific extraction methods.
        """
        error_def = self._config.get("errors", {}).get(error_type, {})

        if error_type in ("ambiguous_data_labels",
                          "ambiguous_experimental_phases"):
            info = self._extract_ambiguous_labels_info(
                log_text, error_def, error_type)
            if full_log:
                # The choices can be missing from the error text, or
                # cut in it; the command's log has them.
                # - phenix.refine prints the message with its choices
                #   and then a one-line "Sorry:"; the error text
                #   starts at that line and has no choices.
                # - The client passes the start of the error text
                #   only, so with long paths its list is cut.  The
                #   list of the log is used when it is the same list
                #   with the rest of it.
                # Only the last list of choices of the log is read,
                # and only if it belongs to this error, never the
                # whole log (see the note below); only for an error
                # that has a choices_header in the YAML file (not
                # experimental phases: see there).  The step's own
                # error text, and what the program printed if the
                # step's own list is cut too.
                blocks = [
                    self._last_choices_block(
                        full_log, error_def, printed_only=printed_only)
                    for printed_only in (False, True)]
                own, printed = [
                    block and self._extract_ambiguous_labels_info(
                        block, error_def, error_type) for block in blocks]
                own_text = self._step_error_text(full_log)
                if own and printed and not self._log_list_continues(
                        own_text, own, printed):
                    # what the program printed can be an older list:
                    # only if the step's own list is cut and this is
                    # that list with the rest of it
                    printed = None
                elif printed and not own and not self._list_starts_as(
                        own_text, error_def, printed):
                    # (the step's own text is cut in its first row)
                    printed = None
                # (a printed list that is left is the step's own
                # list with the rest of it, or the only one)
                for from_log in (printed, own):
                    if from_log and (info is None or (
                            from_log["choice_details"]
                            != info.get("choice_details")
                            and self._log_list_continues(
                                log_text, info, from_log))):
                        return from_log
            return info

        # v119.H17: strip_parameter resolutions don't need extracted
        # info (no choices to parse, no labels to classify — the YAML
        # `strip_parameters` list is the entire recovery payload).
        # Return a non-empty marker dict so analyze() doesn't bail at
        # the "if not error_info" check.
        if error_def.get("resolution") == "strip_parameter":
            return {"resolution": "strip_parameter"}

        # force_retry resolutions need no extracted info either — the retry is
        # rebuilt downstream by the BUILD node.  Return a non-empty marker so
        # analyze() doesn't bail at the "if not error_info" check (line ~197).
        if error_def.get("resolution") == "force_retry":
            return {"resolution": "force_retry"}

        # add_parameters resolutions (e.g. autobuild_hl_without_phib) add a fixed
        # flag (use_hl_if_present=False) on retry.  The flag is FILE-KEYED, so we
        # must extract the offending data MTZ from the log here — without it the
        # recovery keys to "" , matches no selected file, and the flag is
        # silently dropped.
        #
        # Use the LAST match, not the first: autobuild prints "Getting column
        # labels from <X> for input data file" for several MTZs earlier in the
        # same log buffer (e.g. an AutoSol internal data file), and the file that
        # actually triggered THIS abort is the most recent one before it.  A
        # first-match grab keys the recovery to the wrong file -> the flag never
        # reaches the reselected data MTZ -> silent no-op.  Fall back to the
        # "Using ... for refinement" line (also last-match).
        if error_def.get("resolution") == "add_parameters":
            # This branch searches the whole of full_log.  The file line lives
            # outside the 500-character error window ai_agent passes, so
            # without it the recovery keys to "" and declines -- which is
            # why autobuild_hl_without_phib had never once fired.
            #
            # The whole log is deliberately NOT searched for the two
            # ambiguous-array errors above (the ambiguous_data_labels
            # error reads one message of it when the error text has no
            # choices, _last_choices_block).  They extract their label
            # CHOICES from text printed INSIDE the error block; given
            # the whole log they pick up an earlier, unrelated
            # "Possible choices" section and select a label from a
            # previous failure.  Measured: IMEAN (correct) becomes FP
            # (from a prior block).
            search_text = full_log or log_text
            ms = re.findall(
                r"Getting column labels from (\S+\.mtz) for input data file",
                search_text)
            if not ms:
                ms = re.findall(
                    r"Using (\S+\.mtz) for refinement", search_text)
            return {"resolution": "add_parameters",
                    "affected_file": ms[-1] if ms else ""}

        return None

    def _last_choices_block(self, full_log: str, error_def: dict,
                            printed_only: bool = False) -> Optional[str]:
        """
        Return the ambiguous-array message of this error from a log.

        A step log of the client is read in its two parts
        (error_classifier._step_log_parts): the step's own error
        text, and if that has no list, what the program printed.  Any
        other text is read as a whole.  The message is looked for at
        the last line of the part that starts with the error's
        ``choices_header`` ("Possible choices:"), whatever kind of
        array that list is for.  (The message is written by
        iotbx.reflection_file_utils: the list of choices, then
        "Please use <parameter>" and "to specify ...", or, with no
        parameter to name, "Please specify ...".)

        Parameters
        ----------
        full_log : str
            The log of the command that failed.
        error_def : dict
            The error's entry in recoverable_errors.yaml.
        printed_only : bool
            Read only what the program printed, not the step's own
            error text.

        Returns
        -------
        str or None
            The nearest non-blank line before the list, the rows of
            the list (the indented lines after the header, up to the
            first line that is blank or not indented), and the text
            that names the parameter, if it follows the list in the
            form of the error's ``keyword_extraction``.  None if the
            error has no ``choices_header``, if the part has no list,
            or if that line before the list does not match one of the
            error's ``detection_patterns`` (the last list is for a
            different kind of array).  Other text after the list is
            not read.
        """
        patterns = []
        for pattern in error_def.get("detection_patterns", []):
            try:
                patterns.append(re.compile(pattern, re.IGNORECASE))
            except re.error:
                continue

        def is_headline(line):
            return any(p.search(line) for p in patterns)

        try:
            from libtbx.langchain.agent.error_classifier import \
                _step_log_parts
        except ImportError:
            from agent.error_classifier import _step_log_parts
        choices_header = error_def.get("choices_header")
        if not choices_header:
            return None
        parts = _step_log_parts(full_log)
        printed, error_text = parts if parts else (full_log, "")
        if printed_only:
            error_text = ""
        header = None
        for text in (error_text, printed):
            lines = text.split('\n')
            for i, line in enumerate(lines):
                if line.strip().startswith(choices_header):
                    header = i
            if header is not None:
                break
        if header is None:
            return None
        start = header - 1
        while start >= 0 and not lines[start].strip():
            start -= 1
        if start < 0 or not is_headline(lines[start]):
            return None

        # the rows of the list: the indented lines after the header
        # (one for each array, of any file type);
        # _extract_ambiguous_labels_info takes the choices from them
        message = [lines[start], lines[header]]
        i = header + 1
        while (i < len(lines) and lines[i].strip()
               and lines[i][:1] in (" ", "\t")):
            message.append(lines[i])
            i += 1
        # the text that names the parameter, where it follows the
        # list: the same pattern that reads it from an error text.
        # (The name is recorded and shown with the recovery; the
        # retry command takes its parameter from
        # data_label_parameters.)
        hint = error_def.get("keyword_extraction")
        if hint:
            try:
                found = re.match(hint, '\n'.join(lines[i:]).lstrip(),
                                 re.IGNORECASE | re.MULTILINE)
            except re.error:
                found = None
            if found:
                message.append(found.group(0))
        return '\n'.join(message)

    def choose_before_run(self, data_file: str,
                          context: Optional[Dict[str, Any]],
                          session) -> Optional[ErrorRecovery]:
        """
        The recovery for a data file with several equally suitable
        arrays, made before phenix.xtriage has stopped on it.

        Parameters
        ----------
        data_file : str
            The reflection file.
        context : dict or None
            As for analyze.
        session : object or None
            As for analyze.

        Returns
        -------
        ErrorRecovery or None
            What analyze returns for the text phenix.xtriage would
            stop with (mtz_inspector.ambiguous_data_message); None if
            it would read the file without labels, if that cannot be
            found out here, or if the session has used up its
            recoveries of this kind.
        """
        try:
            from libtbx.langchain.agent.mtz_inspector import \
                ambiguous_data_message
        except ImportError:
            try:
                from agent.mtz_inspector import ambiguous_data_message
            except ImportError:
                return None
        # no warning of a used-up limit before any stop: analyze gives
        # it when the program has stopped
        if not self._check_retry_limits(session, EARLY_CHOICE_ERROR)[0]:
            return None
        return self.analyze(
            log_text=ambiguous_data_message(
                data_file, self._first_data_parameter()),
            program=FIRST_DATA_PROGRAM, context=context or {},
            session=session)

    def _first_data_parameter(self) -> str:
        """The data label parameter of FIRST_DATA_PROGRAM."""
        return self._config["data_label_parameters"][
            FIRST_DATA_PROGRAM]["parameter"]

    def _extract_ambiguous_labels_info(self, log_text: str,
                                       error_def: dict,
                                       error_type: str = "ambiguous_data_labels") -> Optional[Dict[str, Any]]:
        """
        Extract keyword and choices from ambiguous data labels error.

        Parses error messages like:
            Multiple equally suitable arrays...
            Possible choices:
              /path/data.mtz:IMEAN,SIGIMEAN
              /path/data.mtz:I(+),SIGI(+),I(-),SIGI(-)
            Please use scaling.input.xray_data.obs_labels
            to specify an unambiguous substring.
        """
        result = {
            "keyword": None,
            "choices": [],
            "affected_file": None,
            "choice_details": []  # [(file_path, labels), ...]
        }

        # Extract keyword name (the parameter to use)
        keyword_pattern = error_def.get("keyword_extraction", "")
        if keyword_pattern:
            try:
                match = re.search(keyword_pattern, log_text, re.IGNORECASE | re.MULTILINE)
                if match:
                    result["keyword"] = match.group(1)
            except (re.error, IndexError):
                pass

        # If no keyword found, try common fallbacks
        if not result["keyword"]:
            # Check for common keywords in the text
            common_keywords = [
                "scaling.input.xray_data.obs_labels",
                "miller_array.labels.name",
                "obs_labels",
                "labels.name",
                "labels",
            ]
            for kw in common_keywords:
                if kw in log_text:
                    result["keyword"] = kw
                    break

        # Extract choices (file:labels pairs)
        choice_pattern = error_def.get("choice_extraction", "")
        if choice_pattern:
            for line in log_text.split('\n'):
                line = line.strip()
                try:
                    match = re.match(choice_pattern, line)
                    if match:
                        file_path = match.group(1)
                        labels = match.group(2).strip()
                        result["choices"].append(labels)
                        result["choice_details"].append((file_path, labels))
                        if not result["affected_file"]:
                            result["affected_file"] = file_path
                except (re.error, IndexError):
                    continue

        # Validation: we need at least choices to proceed
        if not result["choices"]:
            return None

        # Default keyword if still not found - depends on error type
        if not result["keyword"]:
            if error_type == "ambiguous_experimental_phases":
                result["keyword"] = "miller_array.labels.name"
            else:
                result["keyword"] = "obs_labels"

        return result

    # =========================================================================
    # RESOLUTION
    # =========================================================================

    def _determine_recovery(self, error_type: str, error_info: Dict[str, Any],
                           program: str, context: Dict[str, Any]) -> Optional[ErrorRecovery]:
        """
        Determine the recovery strategy based on error type and context.
        """
        if error_type == "ambiguous_data_labels":
            return self._resolve_ambiguous_labels(error_info, program, context)
        elif error_type == "ambiguous_experimental_phases":
            return self._resolve_ambiguous_phases(error_info, program, context)

        # v119.H17: generic strip_parameter resolution.  Any error
        # whose YAML declares `resolution: strip_parameter` and
        # provides a `strip_parameters` list is dispatched here.
        # Used by:
        #   - missing_phib_input_map_file (the H17 trigger)
        #   - rfree_flags_mismatch (retroactive — the resolution was
        #     declared in YAML but had no code wiring before H17)
        error_def = self._config.get("errors", {}).get(error_type, {})
        if error_def.get("resolution") == "strip_parameter":
            return self._resolve_strip_parameter(error_type, error_def, program)

        # rfree_flags_missing (and any future force_retry error): the fix is
        # not a flag edit but a retry — the server-side BUILD node rebuilds the
        # command with empty files={}, re-selecting the locked R-free MTZ (or
        # falling back to generate=True).  See _resolve_force_retry.
        if error_def.get("resolution") == "force_retry":
            return self._resolve_force_retry(error_type, error_def, program)

        # add_parameters (e.g. autobuild_hl_without_phib): retry with a fixed
        # flag added, keyed to the affected data MTZ so command_builder merges it
        # when that file is reselected.  Passes error_info for the affected_file.
        if error_def.get("resolution") == "add_parameters":
            return self._resolve_add_parameters(
                error_type, error_def, program, error_info)

        return None

    def _resolve_strip_parameter(self, error_type: str,
                                 error_def: Dict[str, Any],
                                 program: str) -> Optional[ErrorRecovery]:
        """
        Build a recovery that strips one or more parameters from the
        retry command.

        Generic — works for any error whose YAML declares
        ``resolution: strip_parameter`` and a non-empty
        ``strip_parameters`` list.  Examples:

        - ``missing_phib_input_map_file``: strip ``map_file=``,
          ``input_map_file=``, etc.  Used when autobuild is given a
          map_file MTZ lacking PHIB phase columns.
        - ``rfree_flags_mismatch``: strip
          ``xray_data.r_free_flags.generate=True``.  Used when the
          input MTZ already has R-free flags.

        The actual stripping happens in the executor (see
        PATCH_NOTES_H17 for the contract regex).  This handler just
        emits the list of flag-name prefixes to remove.

        Args:
            error_type: The YAML error key (e.g.
                "missing_phib_input_map_file").
            error_def: The full YAML entry for this error.
            program: The program that produced the error (for
                retry_program).

        Returns:
            ErrorRecovery with non-empty ``strip_flags``, or None if
            the YAML is malformed (e.g. empty strip_parameters list).
        """
        strip_list = error_def.get("strip_parameters", [])
        if not strip_list:
            return None

        description = error_def.get("description", error_type)
        return ErrorRecovery(
            error_type=error_type,
            affected_file="",      # not specific to a single file
            flags={},              # nothing to ADD
            strip_flags=list(strip_list),
            reason=("Stripping parameter(s) %s from %s retry: %s"
                    % (strip_list, program, description)),
            retry_program=program,
            selected_choice="",
        )

    def _resolve_force_retry(self, error_type: str,
                             error_def: Dict[str, Any],
                             program: str) -> Optional[ErrorRecovery]:
        """
        Build a recovery that simply forces a retry of the program — with
        NO flag additions and NO flag strips.

        Mirror of _resolve_strip_parameter, but for errors whose YAML declares
        ``resolution: force_retry``.  The fix lives downstream: the forced
        retry is rebuilt by the server-side BUILD node / command_builder, which
        re-selects files with empty ``files={}`` — substituting the locked
        R-free MTZ (``context.rfree_mtz``) for the data slot when one is locked
        (preserving R-free flag continuity), or falling back to
        ``generate=True`` when no MTZ is locked.  This handler therefore emits
        an ErrorRecovery with empty ``flags`` AND empty ``strip_flags``; the
        only payload is the force-retry signal (``retry_program``), which
        _handle_recovery turns into ``set_force_retry_program``.

        Used by:
        - ``rfree_flags_missing``: "No array of R-free flags found" — retry so
          the builder re-selects the locked R-free MTZ.

        Args:
            error_type: The YAML error key (e.g. "rfree_flags_missing").
            error_def: The full YAML entry for this error.
            program: The program that produced the error (fallback retry target
                if the YAML omits ``retry_program``).

        Returns:
            ErrorRecovery with empty flags and empty strip_flags, carrying the
            retry_program signal.
        """
        retry_program = error_def.get("retry_program", program)
        description = error_def.get("description", error_type)
        return ErrorRecovery(
            error_type=error_type,
            affected_file="",      # not specific to a single file
            flags={},              # nothing to ADD
            strip_flags=[],        # nothing to STRIP
            reason=("Forcing retry of %s; builder re-selects files "
                    "(incl. locked R-free MTZ): %s"
                    % (retry_program, description)),
            retry_program=retry_program,
            selected_choice="",
        )

    def _resolve_add_parameters(self, error_type: str, error_def: dict,
                                program: str,
                                error_info: Dict[str, Any]) -> Optional[ErrorRecovery]:
        """Add fixed parameters on retry (e.g. use_hl_if_present=False).

        The parameters in the YAML ``add_parameters`` map are returned as a
        FILE-KEYED recovery (keyed to ``error_info['affected_file']``) so
        command_builder merges them — and the post-assembly injection appends
        them to the command string — when that file is reselected on retry.
        Modelled on the file-keyed obs_labels recovery; NOT a global flag.

        If no affected_file could be extracted, decline recovery (return None)
        rather than fire a recovery whose flag would key to "" and silently
        never reach the command.
        """
        add = dict(error_def.get("add_parameters", {}))
        affected_file = error_info.get("affected_file", "")
        retry_program = error_def.get("retry_program", program)
        if not affected_file or not add:
            return None
        return ErrorRecovery(
            error_type=error_type,
            affected_file=affected_file,
            flags=add,
            strip_flags=[],
            reason=("Adding %s on retry of %s (%s)"
                    % (add, retry_program, error_type)),
            retry_program=retry_program,
            selected_choice="",
        )

    def _file_of_choice(self, error_info: Dict[str, Any],
                        selected: str) -> str:
        """
        File that lists the selected labels.

        The choices of one message can be in different files.  Returns the
        first file listed with the selected labels; without that
        information, the first file of the message.
        """
        for file_path, labels in error_info.get("choice_details", []):
            if labels == selected:
                return file_path
        return error_info.get("affected_file", "unknown")

    def _arrays_from_files(self, error_info: Dict[str, Any],
                           choices: List[str]) -> Dict[str, tuple]:
        """
        What iotbx reads of each choice in its file.

        Parameters
        ----------
        error_info : dict
            What was extracted from the message (the file of each
            choice).
        choices : list of str
            The label strings of the choices, as the message has them.

        Returns
        -------
        dict
            {choice: (anomalous flag, whether phenix.xtriage accepts
            the array, resolution limit)}
            for the choices
            that their file holds as an array of observations
            (mtz_inspector.observation_arrays).  A choice is missing
            if its file cannot be read here (a file of another
            machine, no cctbx) or does not hold it: the names of its
            labels then decide.  Labels listed for several files:
            missing unless each file holds them with the same flag;
            accepted if accepted in each; the lowest resolution.
        """
        try:
            from libtbx.langchain.agent.mtz_inspector import \
                observation_arrays
        except ImportError:
            try:
                from agent.mtz_inspector import observation_arrays
            except ImportError:
                return {}
        arrays_of = {}
        found = {}
        for choice in set(choices):
            # (the same labels can be listed for several files: what
            # is true of the array in each of them)
            paths = [file_path for file_path, labels in
                     error_info.get("choice_details", [])
                     if labels == choice] or [
                         self._file_of_choice(error_info, choice)]
            in_files = []
            for path in paths:
                if path not in arrays_of:
                    arrays_of[path] = dict(
                        (found_array[0], found_array[1:])
                        for found_array in observation_arrays(path))
                in_files.append(arrays_of[path].get(choice))
            if None in in_files or len(
                    set(in_file[0] for in_file in in_files)) > 1:
                continue
            found[choice] = (
                in_files[0][0], all(in_file[1] for in_file in in_files),
                max(in_file[2] for in_file in in_files))
        return found

    @staticmethod
    def _step_error_text(full_log: str) -> str:
        """The step's own error text of a step log of the client
        (error_classifier._step_log_parts); "" for another text."""
        try:
            from libtbx.langchain.agent.error_classifier import \
                _step_log_parts
        except ImportError:
            from agent.error_classifier import _step_log_parts
        parts = _step_log_parts(full_log)
        return parts[1] if parts else ""

    @staticmethod
    def _list_starts_as(own_text: str, error_def: dict,
                        from_log: Dict[str, Any]) -> bool:
        """Whether a list that the program printed can be the list
        that the step's own error text is cut in, before its first
        choice is complete: the text after the header of the list
        (choices_header), if there is any, is the start of the first
        row of the printed list."""
        header = error_def.get("choices_header")
        lines = own_text.rstrip().split('\n')
        starts = [i for i, line in enumerate(lines)
                  if header and line.strip().startswith(header)]
        if not starts or starts[-1] == len(lines) - 1:
            return True
        return ("%s:%s" % from_log["choice_details"][0]).startswith(
            lines[-1].strip())

    @staticmethod
    def _log_list_continues(log_text: str, info: Dict[str, Any],
                            from_log: Dict[str, Any]) -> bool:
        """
        Whether an error text is cut in its list of choices and the
        choices of a log are the same list with the rest of it.

        Parameters
        ----------
        log_text : str
            The error text.
        info, from_log : dict
            What was extracted from the error text and from the log.

        Returns
        -------
        bool
            True if the choices of the error text are those of the
            log at the same places, in the same files, and the error
            text ends either with its last choice, which may then be
            the start of the log's, or with the start of the next row
            of the log's list.  An error text that goes on in another
            way after its list is complete: its own list is used.
        """
        short = info.get("choice_details", [])
        full = from_log.get("choice_details", [])
        if len(full) < len(short):
            return False
        if list(short[:-1]) != list(full[:len(short) - 1]):
            return False
        last, same_place = short[-1], full[len(short) - 1]
        if last[0] != same_place[0]:
            return False
        end = log_text.rstrip()
        if end.endswith(last[1]):
            return same_place[1].startswith(last[1])
        # cut in the next row, before its labels
        last_line = end.split('\n')[-1].strip()
        return (last[1] == same_place[1] and len(full) > len(short)
                and ("%s:%s" % full[len(short)]).startswith(last_line))

    def _resolve_ambiguous_labels(self, error_info: Dict[str, Any],
                                  program: str,
                                  context: Dict[str, Any]) -> Optional[ErrorRecovery]:
        """
        Resolve ambiguous data labels by selecting appropriate array.

        Selection logic:
        1. Determine if program/context needs anomalous data
        2. Classify each choice as anomalous or merged: as iotbx
           reads the file, or by the names of its labels if it is
           not found there
        3. Select the appropriate choice
        4. If one file has all the choices and one of them is an
           array of anomalous observations (the first of several),
           the flags give that array to the programs that measure the
           anomalous signal or need anomalous data, whatever was
           selected; one of them that failed is retried with it.
           Not an array that phenix.xtriage does not accept or, for
           the program that measures the signal, one of lower
           resolution than the selected array
           (anomalous_max_d_min_ratio in recoverable_errors.yaml)
        5. Build the recovery with correct parameter
        """
        choices = error_info.get("choices", [])
        keyword = error_info.get("keyword")
        if not choices or not keyword:
            return None

        # Determine if we need anomalous data
        needs_anomalous = self._needs_anomalous_data(program, context)

        # Classify choices: as iotbx reads the file; a choice that
        # is not found that way, by the names of its labels.  (An
        # array with an anomalous name is no merged one: iotbx can
        # write ",merged" after the labels of Bijvoet pairs.)
        arrays = self._arrays_from_files(error_info, choices)
        anomalous_choices = [
            c for c in choices
            if (arrays[c][0] if c in arrays
                else self._is_anomalous_label(c))]
        # (a known name of merged data, IMEAN or FP, is taken before
        # another array that is not anomalous, such as the data of a
        # derivative: see other_choices below)
        merged_choices = [c for c in choices if c not in anomalous_choices
                          and self._is_merged_label(c)]

        # (an anomalous array that phenix.xtriage does not accept, too
        # incomplete or with too few acentric reflections, is taken
        # only if there is no other; and one that was not read from
        # its file only if none was read)
        accepted = [c for c in anomalous_choices
                    if c in arrays and arrays[c][1]]
        known = [c for c in anomalous_choices if c in arrays]
        if not known:
            accepted = list(anomalous_choices)

        # Select appropriate choice with clear reasoning
        if needs_anomalous:
            if anomalous_choices:
                selected = (accepted or known or anomalous_choices)[0]
                reason = f"Selected anomalous data for {program} (phasing workflow)"
            else:
                # No anomalous available - warn but proceed
                selected = choices[0]
                reason = f"WARNING: No anomalous data found for {program}, using first available"
        else:
            other_choices = [c for c in choices
                             if c not in anomalous_choices]
            if merged_choices:
                selected = merged_choices[0]
                reason = f"Selected merged data for {program}"
            elif other_choices:
                # no known name of a merged array (FOBS, IOBS): an
                # array that is not anomalous is the merged one
                selected = other_choices[0]
                reason = f"Using first available data array for {program}"
            else:
                # Only anomalous available - that's okay for most programs
                selected = (accepted or known or anomalous_choices)[0]
                reason = f"Using anomalous data (only option) for {program}"

        # Extract the main label for the flag value
        # E.g., "I_CuKa(+),SIGI_CuKa(+),I_CuKa(-)" -> "I_CuKa(+)"
        label_value = self._extract_main_label(selected)

        # A program that measures the anomalous signal (the workflow
        # offers experimental phasing from what it reports) and the
        # programs that need anomalous data (the phasing that may
        # follow) get the anomalous array of the file, whatever the
        # request says and whichever program failed.  The flags carry
        # that array under the label parameter of each of them, and
        # the command builder gives a program the flag that names its
        # own parameter.  The stored label, which the other programs
        # that read the file get, stays the choice above.  (The
        # parameters' names are taken from data_label_parameters: the
        # client cuts a long message before the name.  With the
        # choices in several files the choice is also one of the
        # file: the request decides.  With several anomalous arrays
        # it is not known which one is meant: the first is taken, so
        # that the phasing programs do not get merged data.  The
        # first label of an array selects that array alone: iotbx
        # prefers the array that has the whole label.)
        retry_choice = selected
        flags = {keyword: label_value}
        files = set(file_path for file_path, _ in
                    error_info.get("choice_details", []))
        # Not an array that phenix.xtriage does not accept: it stops
        # on it, and with the merged array it runs.  And a program of
        # anomalous_when_present gets the anomalous array only if it
        # goes to about the resolution of the selected one (not
        # lower, not higher): the
        # session takes the resolution of the data from what
        # phenix.xtriage reports.
        ratio = self._config.get("anomalous_max_d_min_ratio")
        same_limit = [
            c for c in accepted
            if not ratio or c not in arrays or selected not in arrays
            or (arrays[c][2] <= ratio * arrays[selected][2]
                and arrays[selected][2] <= ratio * arrays[c][2])]
        if len(files) == 1 and selected not in anomalous_choices:
            parameters = self._config.get("data_label_parameters") or {}
            for name, entry in parameters.items():
                if self._program_in(name, "anomalous_when_present"):
                    if same_limit:
                        flags[entry["parameter"]] = self._extract_main_label(
                            same_limit[0])
                elif self._program_in(name, "anomalous") and accepted:
                    # (the array whose signal is measured, if one
                    # is; else the first that is accepted)
                    flags[entry["parameter"]] = self._extract_main_label(
                        (same_limit or accepted)[0])
            if (same_limit
                    and self._program_in(program, "anomalous_when_present")):
                retry_choice = same_limit[0]
                flags[keyword] = self._extract_main_label(retry_choice)
                reason = (f"Selected anomalous data for {program} (it "
                          f"measures the anomalous signal); the other "
                          f"programs get {label_value}")
            elif len(flags) > 1:
                # (the client's notice lists every flag)
                reason += ("; the other flags are for the programs "
                           "that measure or need the anomalous signal")

        return ErrorRecovery(
            error_type="ambiguous_data_labels",
            affected_file=self._file_of_choice(error_info, selected),
            flags=flags,
            reason=reason,
            retry_program=program,
            selected_choice=retry_choice,
            all_choices=choices,
            selected_label=label_value,
            selected_label_pair=selected
        )

    def _resolve_ambiguous_phases(self, error_info: Dict[str, Any],
                                  program: str,
                                  context: Dict[str, Any]) -> Optional[ErrorRecovery]:
        """
        Resolve ambiguous experimental phase labels by selecting appropriate HL coefficients.

        For phenix.refine and other refinement programs, we typically want the
        standard HL coefficients (HLAM,HLBM,HLCM,HLDM) not the anomalous ones
        (HLanomA,HLanomB,HLanomC,HLanomD).

        Selection logic:
        1. Check if this is a phasing program that needs anomalous HL
        2. Otherwise prefer standard (non-anomalous) HL coefficients
        """
        choices = error_info.get("choices", [])
        keyword = error_info.get("keyword")
        if not choices or not keyword:
            return None

        # Classify HL coefficient choices
        standard_hl = []
        anomalous_hl = []

        for choice in choices:
            if self._is_anomalous_hl(choice):
                anomalous_hl.append(choice)
            else:
                standard_hl.append(choice)

        # Determine if we need anomalous phases
        needs_anomalous = self._needs_anomalous_data(program, context)

        # Select appropriate choice
        if needs_anomalous:
            if anomalous_hl:
                selected = anomalous_hl[0]
                reason = f"Selected anomalous HL coefficients for {program} (phasing workflow)"
            elif standard_hl:
                selected = standard_hl[0]
                reason = f"Using standard HL coefficients for {program} (no anomalous available)"
            else:
                selected = choices[0]
                reason = f"Using first available HL coefficients for {program}"
        else:
            # For refinement, prefer standard (non-anomalous) HL coefficients
            if standard_hl:
                selected = standard_hl[0]
                reason = f"Selected standard HL coefficients for {program}"
            elif anomalous_hl:
                selected = anomalous_hl[0]
                reason = f"Using anomalous HL coefficients for {program} (only option available)"
            else:
                selected = choices[0]
                reason = f"Using first available HL coefficients for {program}"

        # Extract the main label for the flag value
        label_value = self._extract_main_label(selected)

        return ErrorRecovery(
            error_type="ambiguous_experimental_phases",
            affected_file=self._file_of_choice(error_info, selected),
            flags={keyword: label_value},
            reason=reason,
            retry_program=program,
            selected_choice=selected,
            all_choices=choices,
            selected_label=label_value,
            selected_label_pair=selected
        )

    def _is_anomalous_hl(self, label: str) -> bool:
        """
        Check if HL coefficient label indicates anomalous phases.

        Anomalous HL typically have 'anom' in the name:
        - HLanomA, HLanomB, HLanomC, HLanomD
        """
        label_lower = label.lower()
        return 'anom' in label_lower

    # =========================================================================
    # LABEL CLASSIFICATION
    # =========================================================================

    def _needs_anomalous_data(self, program: str, context: Dict[str, Any]) -> bool:
        """
        Determine if the program/context needs anomalous data.

        Checks in order:
        1. Program type (autosol, hyss, etc. need anomalous)
        2. Project advice keywords (SAD, MAD, anomalous), and the
           directives taken from the advice
        3. Experiment type
        4. History (previous phasing programs)
        """
        # 1. Check program preference from config
        if self._program_in(program, "anomalous"):
            return True

        # 2. Check project advice for keywords: whole words, and not
        # in the name of a file ("made" has "mad"; a file can be
        # called sad.mtz or peak.sad).  Blanks and line breaks count
        # as one blank.
        advice = " ".join(without_file_names(
            context.get("project_advice") or "").lower().split())
        anomalous_keywords = self._context_keywords.get("anomalous_workflow", [])
        for kw in anomalous_keywords:
            if re.search(r"(?<![a-z0-9.])%s(?![a-z0-9])"
                         % re.escape(kw.strip().lower()), advice):
                return True

        # 2b. The directives taken from the advice ask for experimental
        # phasing (_with_users_request)
        if context.get("experimental_phasing_requested"):
            return True

        # 3. Check experiment type
        exp_type = (context.get("experiment_type") or "").lower()
        if exp_type in ["sad", "mad", "mrsad"]:
            return True

        # 4. Check history for phasing programs: the programs that
        # need anomalous data (program_data_preferences.anomalous),
        # by the name of the program that was run, not by a word in
        # its command ("ordered_solvent" has "solve")
        for entry in context.get("history", []):
            if isinstance(entry, dict):
                words = (entry.get("program") or entry.get("command")
                         or "").split()
                if words and self._program_in(words[0], "anomalous"):
                    return True

        return False

    def _program_in(self, program: str, preference: str) -> bool:
        """
        Say whether a program is in a list of program_data_preferences
        (recoverable_errors.yaml), with or without "phenix." in front.
        """
        name = program.lower().replace("phenix.", "")
        return any(name == listed.lower().replace("phenix.", "")
                   for listed in self._program_prefs.get(preference) or [])

    def _is_anomalous_label(self, label: str) -> bool:
        """
        Check if label string indicates anomalous data.

        Matches patterns like I(+), F(-), DANO, *anom, etc.
        """
        patterns = self._label_patterns.get("anomalous_indicators", [])
        label_lower = label.lower()

        for pattern in patterns:
            try:
                if re.search(pattern, label, re.IGNORECASE):
                    return True
            except re.error:
                # Simple string match as fallback
                if pattern.lower() in label_lower:
                    return True

        return False

    def _is_merged_label(self, label: str) -> bool:
        """
        Check if label string indicates merged data.

        Matches patterns like IMEAN, FMEAN, F_obs, etc.
        """
        patterns = self._label_patterns.get("merged_indicators", [])
        label_lower = label.lower()

        for pattern in patterns:
            try:
                if re.search(pattern, label, re.IGNORECASE):
                    return True
            except re.error:
                # Simple string match as fallback
                if pattern.lower() in label_lower:
                    return True

        return False

    def _extract_main_label(self, label_string: str) -> str:
        """
        Extract the main label from a comma-separated label string.

        PHENIX typically wants just the first column name.
        E.g., "I_CuKa(+),SIGI_CuKa(+),I_CuKa(-),SIGI_CuKa(-)" -> "I_CuKa(+)"
        """
        if not label_string:
            return label_string

        parts = label_string.split(",")
        return parts[0].strip() if parts else label_string

    # =========================================================================
    # RETRY TRACKING
    # =========================================================================

    def _check_retry_limits(self, session, error_type: str) -> Tuple[bool, Optional[str]]:
        """
        Check if we've exceeded retry limits for this error type.

        Returns (can_retry, reason_if_not).
        """
        if session is None:
            # No session = no tracking = allow retry
            return True, None

        error_def = self._config.get("errors", {}).get(error_type, {})
        max_retries = error_def.get("max_retries", 3)

        attempts = session.data.get("recovery_attempts", {}).get(error_type, {})
        count = attempts.get("count", 0)

        if count >= max_retries:
            files_tried = attempts.get("files_tried", {})
            return False, f"Max recovery attempts ({max_retries}) reached. Tried: {files_tried}"

        return True, None

    def _update_retry_tracking(self, session, error_type: str,
                               affected_file: str, selected_choice: str):
        """
        Update session with new retry attempt.

        Tracks:
        - Total count per error type
        - Which files we've tried
        - Which choices we've selected per file
        """
        if session is None:
            return

        recovery_attempts = session.data.setdefault("recovery_attempts", {})
        type_attempts = recovery_attempts.setdefault(error_type, {
            "count": 0,
            "files_tried": {}
        })

        # Increment count
        type_attempts["count"] = type_attempts.get("count", 0) + 1

        # Track which choices we've tried for this file
        files_tried = type_attempts.setdefault("files_tried", {})
        file_choices = files_tried.setdefault(affected_file, [])
        if selected_choice not in file_choices:
            file_choices.append(selected_choice)

    def _log_max_retries(self, error_type: str, reason: str):
        """Log when max retries reached."""
        print(f"\n{'='*60}")
        print(f"[WARNING] RECOVERY LIMIT REACHED")
        print(f"Error type: {error_type}")
        print(f"Reason: {reason}")
        print(f"The agent will not attempt further automatic recovery.")
        print(f"{'='*60}\n")


# =============================================================================
# MODULE-LEVEL CONVENIENCE FUNCTIONS
# =============================================================================

_analyzer_instance = None

def get_analyzer() -> ErrorAnalyzer:
    """Get singleton ErrorAnalyzer instance."""
    global _analyzer_instance
    if _analyzer_instance is None:
        _analyzer_instance = ErrorAnalyzer()
    return _analyzer_instance


def analyze_error(log_text: str, program: str,
                  context: Dict[str, Any], session) -> Optional[ErrorRecovery]:
    """
    Convenience function to analyze an error.

    Equivalent to ErrorAnalyzer().analyze(...).
    """
    return get_analyzer().analyze(log_text, program, context, session)


def _plain_xtriage_settings():
    """The settings a phenix.xtriage command of the agent's own form
    may have: those of the program's optional input files
    (knowledge/programs.yaml), none of which selects data."""
    try:
        from libtbx.langchain.knowledge.yaml_loader import \
            get_program_inputs
    except ImportError:
        try:
            from knowledge.yaml_loader import get_program_inputs
        except ImportError:
            return ()
    optional = (get_program_inputs(FIRST_DATA_PROGRAM) or {}).get(
        "optional") or {}
    return tuple(entry["flag"] for entry in optional.values()
                 if (entry.get("flag") or "").endswith("="))


def _phil_reads_as_written(value):
    """True if PHIL reads <a name>=value as one setting with that value.

    phenix.xtriage gives each of its arguments to PHIL, a file as
    <its parameter>=<path>.  A value with a ";", a brace or a blank is
    not read as written, and a "$" stands for a variable there, so the
    program does not get the file the value names.

    Parameters
    ----------
    value : str
        The value of a setting as the command has it.

    Returns
    -------
    bool
        False also where PHIL is not available or cannot read it.
    """
    if "$" in value:
        return False
    try:
        import libtbx.phil
        objects = libtbx.phil.parse("file_name=%s" % value).objects
        return len(objects) == 1 \
            and [word.value for word in objects[0].words] == [value]
    except Exception:
        return False


def _data_file_of_plain_xtriage(words):
    """The MTZ file of a phenix.xtriage command of the plain form the
    agent builds: the data file by its absolute path, and beside it
    only settings of _plain_xtriage_settings whose value is a file that
    is there.  The data file is there too, and PHIL reads each of the
    paths as it is written (_phil_reads_as_written).

    Any other word (a label under any name, a parameter file, another
    file, a space group, an option, a setting with more in its value
    than a file) may select the data or change what the program reads,
    and is not interpreted here.

    Parameters
    ----------
    words : list of str
        The words of the command about to run, as the client runs
        them.

    Returns
    -------
    str or None
        The path as phenix.xtriage reads it (os.path.abspath, in
        iotbx.phil), which is the path its stop names; None for any
        other command.
    """
    if not words or words[0] != FIRST_DATA_PROGRAM:
        return None
    files = [word for word in words[1:] if "=" not in word]
    if len(files) != 1 or not files[0].lower().endswith(".mtz") \
            or not os.path.isabs(files[0]) \
            or not os.path.isfile(files[0]) \
            or not _phil_reads_as_written(files[0]):
        return None
    plain = _plain_xtriage_settings()
    for word in words[1:]:
        if "=" not in word:
            continue
        flags = [flag for flag in plain if word.startswith(flag)]
        value = word[len(flags[0]):] if flags else ""
        if not flags or not os.path.isfile(value) \
                or not _phil_reads_as_written(value):
            return None
    return os.path.abspath(files[0])


def label_command_before_run(command, words, session,
                             context: Optional[Dict[str, Any]] = None
                             ) -> Tuple[str, Optional[ErrorRecovery]]:
    """
    Give a phenix.xtriage command that is about to run, and would stop
    on a data file with several equally suitable arrays, its label.

    The client calls this for each command before it records and runs
    it.  Only a command that is certain to stop is changed: one of the
    form the agent builds (_data_file_of_plain_xtriage), for a file
    with no recovery stored, on which iotbx finds the tie
    (mtz_inspector.ambiguous_data_message).  The recovery is then the
    one of the stop (ErrorAnalyzer.choose_before_run): it is stored in
    the session and counted as the client stores and counts it after
    the stop, and its label for phenix.xtriage is added to the command.

    Parameters
    ----------
    command : str
        The command about to run.
    words : list of str
        Its words, as the client splits it to run it.
    session : object
        The client's session (get_recovery_strategy,
        set_recovery_strategy, data).
    context : dict, optional
        As for ErrorAnalyzer.analyze.

    Returns
    -------
    tuple
        (command, recovery): the command with the label added and the
        recovery stored, or the command as it was and None.
    """
    data_file = _data_file_of_plain_xtriage(words)
    if data_file is None or session.get_recovery_strategy(data_file):
        return command, None
    analyzer = get_analyzer()
    recovery = analyzer.choose_before_run(data_file, context, session)
    if recovery is None:
        return command, None
    session.set_recovery_strategy(
        recovery.affected_file, recovery.flags, recovery.retry_program,
        recovery.reason, selected_label=recovery.selected_label,
        selected_label_pair=recovery.selected_label_pair)
    parameter = analyzer._first_data_parameter()
    return "%s %s=%s" % (command, parameter, recovery.flags[parameter]), \
        recovery


def early_choice_notice(recovery: ErrorRecovery) -> List[str]:
    """The lines that tell the user of a choice made before a run
    (label_command_before_run): the file, the labels of the programs
    that get their own, and the label of the other programs."""
    lines = ["[NOTICE] DATA FILE WITH SEVERAL ARRAYS",
             "File: %s" % os.path.basename(recovery.affected_file),
             "Data labels chosen before the run:"]
    for key, value in recovery.flags.items():
        lines.append('  %s="%s"' % (key, value))
    lines.append('  Other programs: "%s"' % (
        recovery.selected_label_pair or recovery.selected_label))
    return lines


_detector_instance = None

def get_diagnosis_detector() -> 'DiagnosisDetector':
    """
    Get singleton DiagnosisDetector instance.

    Mirrors get_analyzer() — avoids re-parsing diagnosable_errors.yaml on
    every failed program execution.
    """
    global _detector_instance
    if _detector_instance is None:
        _detector_instance = DiagnosisDetector()
    return _detector_instance


# =============================================================================
# DIAGNOSIS DETECTOR
# =============================================================================

class DiagnosisDetector:
    """
    Detects diagnosable-terminal errors in program result/log text.

    Unlike ErrorAnalyzer (which prepares retry strategies for recoverable
    errors), this class only detects; the caller decides what to do.
    When a match is found the appropriate action is always to stop the run
    and call the LLM for a diagnosis.

    Configuration is loaded from knowledge/diagnosable_errors.yaml.

    The two YAML files (recoverable_errors.yaml / diagnosable_errors.yaml)
    are intentionally kept separate so no error can accidentally be treated
    as both retryable and terminal.

    Usage:
        detector = DiagnosisDetector()
        match = detector.detect(result_text)
        if match:
            error_type, description, excerpt = match
            # ... stop the run and diagnose
    """

    def __init__(self):
        self._config = self._load_config()

    # =========================================================================
    # CONFIGURATION
    # =========================================================================

    def _load_config(self) -> dict:
        """Load diagnosable errors configuration from YAML."""
        if yaml is None:
            print("Warning: PyYAML not available, failure diagnosis disabled")
            return {}

        # Resolve knowledge/ directory relative to this file (agent/).
        # Mirrors the exact path-resolution logic used by ErrorAnalyzer.
        this_dir = os.path.dirname(os.path.abspath(__file__))

        # Primary: parent/knowledge  (agent/ -> ../knowledge/)
        knowledge_dir = os.path.join(os.path.dirname(this_dir), "knowledge")
        yaml_path = os.path.join(knowledge_dir, "diagnosable_errors.yaml")

        if not os.path.exists(yaml_path):
            # Fallback: sibling path  (handles some install layouts)
            yaml_path = os.path.join(this_dir, "..", "knowledge",
                                     "diagnosable_errors.yaml")
            yaml_path = os.path.normpath(yaml_path)

        if not os.path.exists(yaml_path):
            # Missing YAML is not fatal — detection simply returns None always.
            return {}

        try:
            with open(yaml_path, 'r', encoding='utf-8') as f:
                return yaml.safe_load(f) or {}
        except Exception as e:
            print(f"Warning: Could not load diagnosable_errors.yaml: {e}")
            return {}

    # =========================================================================
    # PUBLIC API
    # =========================================================================

    def detect(self, result_text: str) -> Optional[Tuple[str, str, str]]:
        """
        Check result_text for a diagnosable-terminal error.

        Searches all patterns in diagnosable_errors.yaml case-insensitively.
        Returns on the first match.

        Args:
            result_text: The full result/log text from the failing program.

        Returns:
            (error_type, description, excerpt) if a match is found, else None.

            error_type:  Key from the YAML (e.g. 'crystal_symmetry_mismatch').
            description: Human-readable label from the YAML.
            excerpt:     Up to ~20 lines centred on the first matching line,
                         suitable for display in the HTML report and the
                         diagnosis prompt.
        """
        if not result_text:
            return None

        errors = self._config.get("errors", {})

        for error_type, error_def in errors.items():
            patterns = error_def.get("detection_patterns", [])
            for pattern in patterns:
                try:
                    if re.search(pattern, result_text,
                                 re.IGNORECASE | re.DOTALL):
                        description = error_def.get("description", error_type)
                        excerpt = self._extract_excerpt(result_text, pattern)
                        return (error_type, description, excerpt)
                except re.error:
                    # Malformed regex in config — skip this pattern silently.
                    continue

        return None

    def get_hint(self, error_type: str) -> str:
        """
        Return the diagnosis_hint for a given error type.

        Used by build_diagnosis_prompt (server-side) and by the fallback
        rules-only message (client-side, no LLM).

        Returns:
            The hint string, or '' if the error_type is not found.
        """
        error_def = self._config.get("errors", {}).get(error_type, {})
        return error_def.get("diagnosis_hint", "").strip()

    # =========================================================================
    # INTERNAL HELPERS
    # =========================================================================

    def _extract_excerpt(self, text: str, matching_pattern: str,
                         context_lines: int = 10) -> str:
        """
        Extract a readable excerpt centred on the first matching line.

        Args:
            text:             Full result/log text.
            matching_pattern: The regex that triggered detection.
            context_lines:    Number of lines before and after the match to
                              include (default 10, giving ~20 lines total).

        Returns:
            A string containing the matching line plus surrounding context,
            or the last 20 lines of the text as a fallback.
        """
        lines = text.splitlines()

        # Find the first matching line index
        match_idx = None
        for i, line in enumerate(lines):
            try:
                if re.search(matching_pattern, line, re.IGNORECASE):
                    match_idx = i
                    break
            except re.error:
                pass

        if match_idx is None:
            # Pattern matched across lines (DOTALL) — return the tail
            return "\n".join(lines[-20:])

        start = max(0, match_idx - context_lines)
        end   = min(len(lines), match_idx + context_lines + 1)
        return "\n".join(lines[start:end])
