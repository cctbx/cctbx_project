"""
Molecular-replacement routing: Voyager picard or Phaser.

The agent's MR program is phenix.voyager.picard for clients that can run
it, and phenix.phaser otherwise.  Both programs stay registered in
programs.yaml (RULE 4) and both appear in the workflow program lists; the
functions here remove whichever of the two must not run, so at most one
MR program is offered.

Picard is eligible only when all of these hold:

- routing_enabled() is True: routing_enabled in picard's entry in
  knowledge/programs.yaml (the rollback switch);
- the client declared the "voyager_mr" capability
  (session_info["client_capabilities"], protocol 11).  Old clients send
  nothing and keep Phaser, exactly as before: for them picard is only
  removed (gate_mr_programs), never replaced by Phaser, so the programs
  offered are those offered before picard.

When picard is eligible, Phaser is still used if the user asked for it
(explicit_program, which the client sets, or prefer_programs naming it without
picard), told the agent to skip picard (skip_programs), or gave a Phaser
setting picard cannot take (directives program_settings["phenix.phaser"],
or program_settings["default"] where Phaser takes the setting,
with a key other than those in picard_carries(), picard's strategy_flags
in programs.yaml, or a name for one of them, picard_setting_name()),
unless the user named picard (explicit_program or prefer_programs): then
picard runs without that setting.  prefer_programs that names both MR
programs (a plan's MR stage does) is no choice between them.  No advice
text is read here: the choice comes from the client's explicit program
and from the directives.
The Phaser settings picard can take are passed to picard
(command_builder, directive program_settings).  picard has no settings
of its own in directives: those given under its name are dropped
(directive_extractor.validate_directives).

A skip of Phaser (skip_programs) skips MR, as before picard, unless
picard is the explicit program or is in prefer_programs without Phaser
(phaser_skip_ends_mr).

graph_nodes.py applies the gate after every step that can add programs
(workflow selection, directive, explicit-program and plan-stage
injection) and again when the command is built, so a resumed plan or an
LLM choice cannot reach a client that cannot run picard.
"""

import re

PICARD = "phenix.voyager.picard"
PHASER = "phenix.phaser"
VOYAGER_MR_CAPABILITY = "voyager_mr"


def _program_entry(name):
  try:
    from libtbx.langchain.knowledge.yaml_loader import get_program
  except ImportError:
    from knowledge.yaml_loader import get_program
  return get_program(name) or {}


def program_flags(name):
  """
  Strategy flags of a program in knowledge/programs.yaml.

  Parameters
  ----------
  name : str
    Program name.

  Returns
  -------
  set of str
    The names of its strategy_flags (empty if it has none).
  """
  return set((_program_entry(name).get("strategy_flags") or {}).keys())


def routing_enabled():
  """
  The rollback switch: routing_enabled in picard's programs.yaml entry.

  False (or missing) routes every client to Phaser; picard's
  registration, its file category and its readers stay, so sessions that
  already ran picard still load and continue.

  Returns
  -------
  bool
  """
  return bool(_program_entry(PICARD).get("routing_enabled", False))


def picard_carries():
  """
  Phaser settings (directives program_settings) that picard takes.

  These are picard's strategy_flags in programs.yaml: any other Phaser
  setting keeps Phaser when no MR program is chosen, so the routing by
  itself drops no setting that Phaser would have taken, except a value
  under the alias of a label setting (labels) that cannot be read as
  labels: picard runs without it (phaser_settings_for_picard).  With
  picard as
  the explicit program or preferred, picard runs and such a setting is
  left out of its command.

  Returns
  -------
  set of str
  """
  return program_flags(PICARD)


def picard_setting_name(key):
  """
  The picard setting a Phaser setting stands for.

  A setting written for Phaser (directives program_settings) may name
  one of picard's settings differently: phaser_setting_aliases in
  picard's programs.yaml entry ("labels" for obs_labels, as the
  directive extraction writes the user's data labels).

  Parameters
  ----------
  key : str
    The name of a Phaser setting.

  Returns
  -------
  str
    The alias target, or key itself when it has none.
  """
  aliases = _program_entry(PICARD).get("phaser_setting_aliases") or {}
  if not isinstance(aliases, dict):
    return key
  return aliases.get(key, key)


def _labels_value(value, label_pattern):
  """
  A list of column labels as the text of one command-line argument.

  Parameters
  ----------
  value : object
    A string of labels separated by commas or white space
    ("IOBS, SIGIOBS"), or a list or tuple of such strings
    (["IOBS", "SIGIOBS"]).
  label_pattern : str
    Regular expression that one label must match in full
    (label_settings in picard's programs.yaml entry).

  Returns
  -------
  str or None
    The labels joined by commas ("IOBS,SIGIOBS"); None when the value
    is of another type, is empty, or has a piece that is not a label
    (a quote, an "=", another argument).
  """
  if isinstance(value, str):
    value = [value]
  if not isinstance(value, (list, tuple)):
    return None
  labels = []
  for piece in value:
    if not isinstance(piece, str):
      return None
    labels.extend(piece.replace(",", " ").split())
  if not labels:
    return None
  for label in labels:
    if not re.fullmatch(label_pattern, label):
      return None
  return ",".join(labels)


def phaser_settings_for_picard(settings):
  """
  The settings picard takes from those written for Phaser.

  Parameters
  ----------
  settings : dict
    directives program_settings["phenix.phaser"].

  Returns
  -------
  dict
    Keyed by picard's names (picard_setting_name), only those picard
    carries (picard_carries).  A setting given under picard's own name
    is kept ahead of one given under an alias.  A value under picard's
    own name is passed as it is.  A value under an alias, for a setting
    that is a list of column labels (label_settings in picard's
    programs.yaml entry), is passed as _labels_value gives it; one that
    cannot be read as labels is left out.
  """
  entry = _program_entry(PICARD)
  flags = entry.get("strategy_flags") or {}
  label_settings = entry.get("label_settings") or {}
  out = {}
  if not isinstance(settings, dict):
    return out
  for own_name in (False, True):
    for key, value in settings.items():
      name = picard_setting_name(key)
      if name not in flags or (name == key) != own_name:
        continue
      if name != key and name in label_settings:
        value = _labels_value(value, label_settings[name])
        if value is None:
          continue
      out[name] = value
  return out


def client_supports_picard(session_info):
  """
  Say whether the client declared the voyager_mr capability.

  Parameters
  ----------
  session_info : dict or None
    The request's session_info; reads "client_capabilities".

  Returns
  -------
  bool
  """
  if not session_info:
    return False
  caps = session_info.get("client_capabilities")
  # (a list of names, as command_builder.capability_list reads it: a
  # string that holds the name is not a declaration)
  if not isinstance(caps, (list, tuple)):
    return False
  return VOYAGER_MR_CAPABILITY in caps


def directives_without_picard(directives):
  """
  Directives with picard taken out wherever they name a program.

  For a client that cannot run picard: before picard, picard was no
  known program and validate_directives dropped it, so a stop after
  picard, or picard in prefer_programs or skip_programs, was no
  directive at all.  (A start with picard was kept, and the command
  for it then failed to build; it is taken out too.)

  Parameters
  ----------
  directives : dict or None

  Returns
  -------
  (dict or None, list of str)
    The directives (a copy when anything was taken out, else the same
    object) and the keys picard was taken out of.
  """
  if not isinstance(directives, dict):
    return directives, []
  out = dict(directives)
  gone = []
  sc = out.get("stop_conditions")
  if isinstance(sc, dict):
    new_sc = dict(sc)
    for key in ("after_program", "start_with_program"):
      if new_sc.get(key) == PICARD:
        del new_sc[key]
        gone.append(key)
    if len(new_sc) != len(sc):
      if new_sc:
        out["stop_conditions"] = new_sc
      else:
        del out["stop_conditions"]
  wf = out.get("workflow_preferences")
  if isinstance(wf, dict):
    new_wf = dict(wf)
    for key in ("prefer_programs", "skip_programs"):
      value = new_wf.get(key)
      if isinstance(value, list) and PICARD in value:
        kept = [p for p in value if p != PICARD]
        if kept:
          new_wf[key] = kept
        else:
          del new_wf[key]
        gone.append(key)
    if new_wf != wf:
      if new_wf:
        out["workflow_preferences"] = new_wf
      else:
        del out["workflow_preferences"]
  if not gone:
    return directives, []
  return out, gone


def _program_lists(directives):
  """Return (prefer_programs, skip_programs) from directives."""
  wf = (directives or {}).get("workflow_preferences") or {}
  if not isinstance(wf, dict):
    return [], []
  return list(wf.get("prefer_programs") or []), \
    list(wf.get("skip_programs") or [])


def _phaser_settings(directives):
  """
  The settings in the directives that are for Phaser.

  Those under Phaser's name, and those under "default" (for every
  program) that Phaser takes (its strategy_flags in programs.yaml:
  the command builder gives Phaser these too; and
  default_settings_for_phaser in picard's entry).
  """
  ps = (directives or {}).get("program_settings") or {}
  if not isinstance(ps, dict):
    return {}
  settings = {}
  default = ps.get("default")
  if isinstance(default, dict):
    flags = set(program_flags(PHASER))
    # (and those Phaser is given another way: default_settings_for_phaser
    # in picard's programs.yaml entry; graph_nodes gives Phaser
    # default.copies as its copy number)
    flags.update(_program_entry(PICARD).get(
      "default_settings_for_phaser") or [])
    settings.update((k, v) for k, v in default.items() if k in flags)
  s = ps.get(PHASER)
  if isinstance(s, dict):
    settings.update(s)
  return settings


def phaser_requested(info):
  """
  Say whether MR is to run with Phaser rather than picard.

  True when Phaser is the program asked for (explicit_program), when
  the directives prefer Phaser and not picard or skip picard and not
  Phaser, and, with no choice of program, when the directives carry a
  Phaser setting that picard does not take.

  Parameters
  ----------
  info : dict
    Keys read: "explicit_program", "directives".

  Returns
  -------
  bool
  """
  info = info or {}
  explicit = info.get("explicit_program")
  if explicit == PHASER:
    return True
  if explicit == PICARD:
    return False
  prefer, skip = _program_lists(info.get("directives"))
  if PHASER in prefer and PICARD not in prefer:
    return True
  if PICARD in skip and PHASER not in skip:
    return True
  # A user who names picard (above, or in prefer_programs)
  # keeps it: settings it does not take are left out of its command
  # (strict_strategy_flags), not read as a request for Phaser.
  # prefer_programs with both MR programs is no choice between them (a
  # plan's MR stage lists both).
  if PICARD in prefer and PHASER not in prefer:
    return False
  carries = picard_carries()
  if any(picard_setting_name(k) not in carries
         for k in _phaser_settings(info.get("directives"))):
    return True
  return False


def phaser_skip_ends_mr(info):
  """
  Say whether a skip of Phaser is a skip of MR altogether.

  True when Phaser is skipped (skip_programs) and picard is neither the
  explicit program nor in prefer_programs without Phaser: such a skip
  means what it meant before picard, no MR.  A skip of both MR programs
  is always a skip of MR.  The answer matters only for a client routed
  to picard; for any other client a skip of Phaser skips MR as before.

  Parameters
  ----------
  info : dict
    Keys read: "explicit_program", "directives".

  Returns
  -------
  bool
  """
  info = info or {}
  prefer, skip = _program_lists(info.get("directives"))
  if PHASER not in skip:
    return False
  if PICARD in skip:
    return True
  return not (info.get("explicit_program") == PICARD or (
      PICARD in prefer and PHASER not in prefer))


def skipped(program, info):
  """
  Say whether the directives skip a program (skip_programs).

  Parameters
  ----------
  program : str
  info : dict
    Key read: "directives".

  Returns
  -------
  bool
  """
  _, skip = _program_lists((info or {}).get("directives"))
  return program in skip


def picard_eligible(info):
  """
  Say whether picard can run for this client: routing on and the
  client declared voyager_mr.  For any other client the routing does
  nothing but remove picard: a picard named in a directive, a plan or
  an LLM reply is no program for it, as before picard.

  Parameters
  ----------
  info : dict
    As for mr_program.

  Returns
  -------
  bool
  """
  return routing_enabled() and client_supports_picard(info)


def mr_program(info):
  """
  Return the MR program for this request.

  Parameters
  ----------
  info : dict
    Keys read: "client_capabilities", "explicit_program", "directives".

  Returns
  -------
  str
    PICARD or PHASER.
  """
  if not routing_enabled():
    return PHASER
  if not client_supports_picard(info):
    return PHASER
  if phaser_requested(info):
    return PHASER
  return PICARD


def _reason(info):
  if not routing_enabled():
    return "picard routing is off"
  if not client_supports_picard(info):
    return "client lacks the %s capability" % VOYAGER_MR_CAPABILITY
  if phaser_requested(info):
    return "Phaser asked for, or given a setting picard does not take"
  return "client supports picard"


def gate_mr_programs(programs, info):
  """
  Keep at most one of picard and Phaser in a list of programs.

  A list with neither is returned as it is.

  The order of the list is kept: the removed program's place is taken by
  the kept one unless that is already in the list, or the client cannot
  run picard (picard is then only removed), or the kept one is skipped
  (skip_programs: a skipped program is not brought back in place of
  the other).  (Once MR has succeeded, graph_nodes.perceive has removed
  both MR programs before this is called, for a client that can run
  picard.)

  Parameters
  ----------
  programs : list of str
  info : dict
    As for mr_program.

  Returns
  -------
  tuple
    (programs, note): the new list, and one line for the debug log, or
    None when nothing changed.
  """
  if not programs:
    return programs, None
  keep = mr_program(info)
  if keep == PICARD:
    drop = PHASER
  else:
    drop = PICARD
  if drop not in programs:
    return programs, None
  if drop == PICARD and not picard_eligible(info):
    # a client that cannot run picard (or routing off): picard is
    # removed and nothing is put in its place, so the programs offered
    # are those offered before picard
    return [p for p in programs if p != PICARD], \
      "MR routing: %s removed (%s)" % (PICARD, _reason(info))
  if keep not in programs and skipped(keep, info):
    return [p for p in programs if p != drop], \
      "MR routing: %s removed (%s; %s is skipped)" % (
        drop, _reason(info), keep)
  result = []
  for p in programs:
    if p == drop:
      if keep not in programs and keep not in result:
        result.append(keep)
    else:
      result.append(p)
  note = "MR routing: %s replaced by %s (%s)" % (drop, keep, _reason(info))
  return result, note


def gate_program(program, info):
  """
  Map one chosen program through the gate.

  For a client that cannot run picard this maps picard to Phaser;
  callers that must not offer Phaser in its place check
  picard_eligible first (graph_nodes does).

  Parameters
  ----------
  program : str
  info : dict
    As for mr_program.

  Returns
  -------
  tuple
    (program, note): the program to run, and one line for the debug log,
    or None when it is unchanged.
  """
  if program not in (PICARD, PHASER):
    return program, None
  keep = mr_program(info)
  if program == keep:
    return program, None
  return keep, "MR routing: %s replaced by %s (%s)" % (
    program, keep, _reason(info))
