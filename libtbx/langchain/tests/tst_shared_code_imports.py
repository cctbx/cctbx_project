"""
Shared-code import safety tests.

The agent/ directory ships with both the client (in PHENIX) and the server.
Shared modules must not import:
  1. LLM/server-only dependencies (langchain_core, openai, anthropic, etc.)
  2. Agent modules that don't exist in the shipped codebase
  3. Third-party packages not bundled with PHENIX

See docs/guides/BACKWARD_COMPATIBILITY.md — RULE 7: The agent/ shared code trap.

Run with:
    PYTHONPATH=. python tests/tst_shared_code_imports.py
"""

import ast
import os
import re
import sys

# Add parent directory to path for imports
sys.path.insert(
    0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from tests.tst_utils import assert_true
from tests.tst_utils import run_tests_with_fail_fast

# =========================================================================
# PHENIX/cctbx Linter "Silencer"
# =========================================================================
# These imports are only used inside function bodies. To prevent
# libtbx.find_unused_imports from flagging them, we reference them here.
(re, assert_true, run_tests_with_fail_fast)

# Ensure sys is used for path manipulation
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

_PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# =========================================================================
# Classification of agent/ modules
# =========================================================================

# Shared modules: run on BOTH client and server.
SHARED_MODULES = [
    "command_builder.py",
    "workflow_engine.py",
    "workflow_state.py",
    "planner.py",
    "command_postprocessor.py",
    "file_utils.py",
    "advice_preprocessor.py",
    "contract.py",
    "mtz_inspector.py",  # v119.H16: imported by command_builder (shared)
]

SERVER_ONLY_MODULES = ["graph_nodes.py"]
CLIENT_ONLY_MODULES = ["session.py", "best_files_tracker.py"]

# =========================================================================
# Import safety rules
# =========================================================================

FORBIDDEN_IN_SHARED = [
    "langchain",
    "langgraph",
    "openai",
    "anthropic",
    "google.generativeai",
    "google.genai",
    "tiktoken",
    "httpx",
]

def _forbidden_imports(source, filename="<text>"):
    """Return (line, name) for each import statement that imports a
    forbidden package.

    Only the import statements are read ("import a.b" and "from a
    import b", which is a.b), wherever they stand: one of several
    names after a comma, a name split between "from" and "import"
    (from google import genai), an import inside try or a function.
    A name is forbidden if it starts with an entry of
    FORBIDDEN_IN_SHARED ("langchain" is also langchain_core).  The
    agent's own modules (libtbx.langchain...) start with none, and a
    relative import is the agent's own.

    Not seen: a module that is imported in any other way (a call of
    importlib.import_module or __import__ under any name, text that
    is executed).
    """
    found = []
    for node in ast.walk(ast.parse(source, filename)):
        names = []
        if isinstance(node, ast.Import):
            names = [alias.name for alias in node.names]
        elif isinstance(node, ast.ImportFrom) and not node.level:
            names = [node.module] + [
                "%s.%s" % (node.module, alias.name)
                for alias in node.names]
        for name in names:
            if any(name.startswith(f) for f in FORBIDDEN_IN_SHARED):
                found.append((node.lineno, name))
                break
    return sorted(found)


def _forbidden_imports_in(names):
    """Return "file:line  name" for each forbidden import in the
    named modules of agent/, each of which must be there."""
    violations = []
    for name in names:
        filepath = os.path.join(_PROJECT_ROOT, "agent", name)
        assert_true(os.path.exists(filepath), "not found: " + name)
        with open(filepath, encoding='utf-8') as f:
            source = f.read()
        violations.extend(
            "%s:%d  %s" % (name, lineno, imported)
            for lineno, imported in _forbidden_imports(source, name))
    return violations


KNOWN_AGENT_MODULES = {
    "advice_preprocessor", "best_files_tracker", "command_builder",
    "command_postprocessor", "contract", "error_classifier", "event_log",
    "file_utils",
    "graph_nodes", "metrics_analyzer", "mtz_inspector", "nl_to_phil",
    "pattern_manager", "perceive_checks", "placement_checker", "planner",
    "program_registry", "rate_limit_handler", "raw_advice_scanner",
    "rules_selector", "session",
    "template_builder", "workflow_engine", "workflow_state",
}

KNOWN_KNOWLEDGE_MODULES = {"program_registration", "prompts_hybrid", "yaml_loader"}

def _get_shared_file_paths():
    """Return absolute paths for shared modules that exist."""
    paths = []
    for name in SHARED_MODULES:
        path = os.path.join(_PROJECT_ROOT, "agent", name)
        if os.path.exists(path):
            paths.append(path)
    return paths

# ---------------------------------------------------------------------------
# Test Functions
# ---------------------------------------------------------------------------

def test_the_import_scanner_reads_every_form():
    """The scanner behind the two tests below sees an import
    statement in every form it can be written in, and takes the
    agent's own modules, and words in a comment or a string, for
    none.  A module imported by a call is not seen."""
    for source, expected in (
            ("import openai", [(1, "openai")]),
            ("import json, openai", [(1, "openai")]),
            ("import  openai.types as t", [(1, "openai.types")]),
            ("from google import genai", [(1, "google.genai")]),
            ("from google import auth, generativeai",
             [(1, "google.generativeai")]),
            ("from langchain_core.prompts import PromptTemplate",
             [(1, "langchain_core.prompts")]),
            ("import os\ntry:\n    from langchain_core.prompts import (\n"
             "        PromptTemplate)\nexcept Exception:\n"
             "    PromptTemplate = None",
             [(3, "langchain_core.prompts")]),
            ("import openai  # libtbx.langchain", [(1, "openai")]),
            ("def f():\n    import anthropic", [(2, "anthropic")]),
            ("import langgraph.graph\nimport openai",
             [(1, "langgraph.graph"), (2, "openai")]),
            # none of these is an import of a forbidden package
            ("from libtbx.langchain.agent import session", []),
            ("import libtbx.langchain.knowledge.yaml_loader", []),
            ("from agent.best_files_tracker import BestFilesTracker",
             []),
            ("from google import protobuf", []),
            ("from . import openai", []),
            ("from .openai import chat", []),
            ("from wrapper import openai", []),
            ("# import openai\ntext = 'import openai'", []),
            # the stated limit: only import statements are read
            ("import importlib\nm = importlib.import_module('httpx')",
             []),
            ("m = __import__('tiktoken')", []),
            ("def import_module(name):\n    return name\n"
             "label = import_module('openai')", []),
            ("import json, os\nfrom datetime import datetime", [])):
        assert_true(_forbidden_imports(source) == expected,
                    "%r: %r" % (source, _forbidden_imports(source)))
    # a module of a list that is not there is a failure, not a module
    # with no forbidden import
    try:
        _forbidden_imports_in(["no_such_module.py"])
    except AssertionError as error:
        assert_true("not found: no_such_module.py" in str(error),
                    str(error))
    else:
        assert_true(False, "a module that is not there was passed over")
    print("  PASSED: the import scanner reads every form")

def test_no_forbidden_imports_in_client_only():
    """The modules that run only on the client (in PHENIX, where
    no language-model package need be installed) import none of
    them either: session.py had a leftover import of
    langchain_core.prompts that nothing used."""
    violations = _forbidden_imports_in(CLIENT_ONLY_MODULES)
    assert_true(not violations,
                "Forbidden import(s) in client-only modules:\n  %s"
                % "\n  ".join(violations))
    print("  PASSED: No forbidden imports in %d client-only modules"
          % len(CLIENT_ONLY_MODULES))

def test_no_forbidden_imports_in_shared():
    violations = _forbidden_imports_in(SHARED_MODULES)
    assert_true(not violations,
                "Found %d forbidden import(s) in shared modules:\n  %s"
                % (len(violations), "\n  ".join(violations)))
    print("  PASSED: No forbidden imports in %d shared modules"
          % len(SHARED_MODULES))

def test_agent_imports_reference_known_modules():
    unknown = []
    for filepath in _get_shared_file_paths():
        basename = os.path.basename(filepath)
        with open(filepath, encoding='utf-8') as f:
            for lineno, line in enumerate(f, 1):
                stripped = line.strip()
                if stripped.startswith("#"): continue
                for m in re.finditer(r'from\s+(?:libtbx\.langchain\.)?agent\.(\w+)', stripped):
                    if m.group(1) not in KNOWN_AGENT_MODULES:
                        unknown.append("%s:%d  agent.%s" % (basename, lineno, m.group(1)))
                for m in re.finditer(r'from\s+(?:libtbx\.langchain\.)?knowledge\.(\w+)', stripped):
                    if m.group(1) not in KNOWN_KNOWLEDGE_MODULES:
                        unknown.append("%s:%d  knowledge.%s" % (basename, lineno, m.group(1)))
    if unknown:
        assert_true(False, "Unknown modules found: " + "\n  ".join(unknown))
    print("  PASSED: All agent/knowledge imports reference known modules")

def test_server_only_has_llm_imports():
    graph_nodes = os.path.join(_PROJECT_ROOT, "agent", "graph_nodes.py")
    if not os.path.exists(graph_nodes):
        print("  SKIP (graph_nodes.py not found)")
        return
    with open(graph_nodes, encoding='utf-8') as f:
        content = f.read()
    has_llm = bool(re.search(r'(?:from|import)\s+(?:langchain_core|langchain_google|langchain_openai)', content))
    has_provider = "provider" in content and ("openai" in content or "google" in content)
    assert_true(has_llm or has_provider, "graph_nodes.py should have LLM imports")
    print("  PASSED: graph_nodes.py correctly contains LLM imports")

def test_shared_imports_are_guarded():
    unguarded = []
    for filepath in _get_shared_file_paths():
        basename = os.path.basename(filepath)
        with open(filepath, encoding='utf-8') as f:
            lines = f.readlines()
        in_try = False
        for i, line in enumerate(lines, 1):
            stripped = line.strip()
            if stripped.startswith("try:"): in_try = True; continue
            if stripped.startswith("except") and "Import" in stripped: in_try = False; continue
            if not (stripped.startswith("from ") or stripped.startswith("import ")): continue
            if (len(line) - len(line.lstrip())) > 8: continue
            if bool(re.match(r'from\s+(?:libtbx\.langchain\.)?(?:agent|knowledge)\.', stripped)) and not in_try:
                unguarded.append("%s:%d  %s" % (basename, i, stripped[:100]))
    if unguarded:
        for u in unguarded: print("    WARNING: %s" % u)
    print("  PASS (warning-only for now)")

def test_log_extraction_imports_as_package_and_by_bare_name():
    """log_extraction imports as libtbx.langchain.log_extraction (without
    libtbx/langchain on sys.path) and as log_extraction (with it)."""
    from libtbx import easy_run
    # the package import, in a new process: folders from which the bare name
    # log_extraction can be imported (the current folder, PYTHONPATH) are
    # taken off sys.path and the top folder of this source tree is added
    top = os.path.dirname(os.path.dirname(_PROJECT_ROOT))
    code = ("import os, sys; "
            "sys.path[:] = [p for p in sys.path if not os.path.isdir("
            "os.path.join(p or os.getcwd(), 'log_extraction'))]; "
            "sys.path.insert(0, sys.argv[1]); "
            "import libtbx.langchain.log_extraction as m; "
            "print('IMPORTED', m.__file__, m.scan.__name__)")
    result = easy_run.fully_buffered([sys.executable, "-c", code, top])
    expected = "IMPORTED %s scan" % os.path.join(
        _PROJECT_ROOT, "log_extraction", "__init__.py")
    assert_true(result.return_code == 0 and expected in result.stdout_lines,
                "import libtbx.langchain.log_extraction: return code %s, "
                "stdout %r, stderr %r" % (result.return_code,
                    result.stdout_lines, result.stderr_lines[-2:]))
    # the bare name, in this process (libtbx/langchain is on sys.path)
    import log_extraction
    structure = log_extraction.scan(
        "phenix.refine\nFinal R-work = 0.20, R-free = 0.25\n")
    assert_true(isinstance(structure, log_extraction.LogStructure),
                "log_extraction.scan returned %r" % type(structure))
    print("  PASSED: log_extraction imports both ways")

def run_all_tests():
    run_tests_with_fail_fast()

if __name__ == "__main__":
    run_all_tests()

