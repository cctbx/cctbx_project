"""
Tests for command_builder module.

Tests the unified command generation pipeline:
1. File selection
2. Strategy building
3. Invariant application
4. Command assembly
"""

from __future__ import absolute_import, division, print_function

import os
import sys

# Add parent to path for imports
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

# Mock libtbx imports - must be done BEFORE importing our modules
if 'libtbx' not in sys.modules:
    import types
    _base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    libtbx = types.ModuleType('libtbx')
    libtbx.__path__ = [_base_dir]
    libtbx.langchain = types.ModuleType('libtbx.langchain')
    libtbx.langchain.__path__ = [_base_dir]
    libtbx.langchain.agent = types.ModuleType('libtbx.langchain.agent')
    libtbx.langchain.agent.__path__ = [os.path.join(_base_dir, 'agent')]
    libtbx.langchain.knowledge = types.ModuleType('libtbx.langchain.knowledge')
    libtbx.langchain.knowledge.__path__ = [os.path.join(_base_dir, 'knowledge')]
    sys.modules['libtbx'] = libtbx
    sys.modules['libtbx.langchain'] = libtbx.langchain
    sys.modules['libtbx.langchain.agent'] = libtbx.langchain.agent
    sys.modules['libtbx.langchain.knowledge'] = libtbx.langchain.knowledge

# First mock yaml_loader
import knowledge.yaml_loader
if 'libtbx.langchain.knowledge.yaml_loader' not in sys.modules:
    sys.modules['libtbx.langchain.knowledge.yaml_loader'] = knowledge.yaml_loader

# Mock pattern_manager
from agent import pattern_manager
if 'libtbx.langchain.agent.pattern_manager' not in sys.modules:
    sys.modules['libtbx.langchain.agent.pattern_manager'] = pattern_manager

# Mock program_registry
from agent import program_registry
if 'libtbx.langchain.agent.program_registry' not in sys.modules:
    sys.modules['libtbx.langchain.agent.program_registry'] = program_registry

# Mock command_builder
from agent import command_builder
if 'libtbx.langchain.agent.command_builder' not in sys.modules:
    sys.modules['libtbx.langchain.agent.command_builder'] = command_builder

# Mock template_builder
from agent import template_builder
if 'libtbx.langchain.agent.template_builder' not in sys.modules:
    sys.modules['libtbx.langchain.agent.template_builder'] = template_builder

# Import command_builder classes for tests
from agent.command_builder import CommandBuilder, CommandContext, get_command_builder


def test_context_from_state():
    """Test CommandContext.from_state()"""
    print("Test: CommandContext.from_state()")

    state = {
        'cycle_number': 5,
        'session_resolution': 2.5,
        'session_info': {
            'experiment_type': 'xray',
            'best_files': {'model': '/data/best.pdb', 'mtz': '/data/best.mtz'},
            'rfree_mtz': '/data/rfree.mtz',
        },
        'workflow_state': {
            'resolution': 2.5,
            'categorized_files': {
                'pdb': ['/data/model.pdb'],
                'mtz': ['/data/data.mtz'],
            },
            'state': 'refine',
        },
        'history': [
            {'cycle_number': 1, 'program': 'phenix.xtriage', 'result': 'SUCCESS'},
        ],
        'corrected_files': {'model': '/data/model.pdb'},
        'strategy': {'nproc': 4},
    }

    ctx = CommandContext.from_state(state)

    assert ctx.cycle_number == 5
    assert ctx.experiment_type == 'xray'
    assert ctx.resolution == 2.5
    assert ctx.rfree_mtz == '/data/rfree.mtz'
    assert ctx.workflow_state == 'refine'
    assert len(ctx.history) == 1
    assert ctx.llm_files == {'model': '/data/model.pdb'}
    assert ctx.llm_strategy == {'nproc': 4}

    print("  PASSED")


def test_output_prefix_generation():
    """Test output prefix generation based on history."""
    print("Test: output prefix generation")

    builder = CommandBuilder()

    # Test with no history
    ctx1 = CommandContext(
        cycle_number=1,
        history=[],
    )
    prefix1 = builder._generate_output_prefix('phenix.refine', ctx1)
    assert prefix1 == 'refine_001', f"Expected refine_001, got {prefix1}"

    # Test with 2 successful refine runs
    ctx2 = CommandContext(
        cycle_number=5,
        history=[
            {'cycle_number': 1, 'program': 'phenix.xtriage', 'result': 'SUCCESS'},
            {'cycle_number': 2, 'program': 'phenix.refine', 'result': 'SUCCESS: done'},
            {'cycle_number': 3, 'program': 'phenix.refine', 'result': 'FAILED: error'},
            {'cycle_number': 4, 'program': 'phenix.refine', 'result': 'SUCCESS: metrics'},
        ],
    )
    prefix2 = builder._generate_output_prefix('phenix.refine', ctx2)
    assert prefix2 == 'refine_003', f"Expected refine_003, got {prefix2}"

    # Test RSR
    ctx3 = CommandContext(
        cycle_number=3,
        history=[
            {'cycle_number': 1, 'program': 'phenix.real_space_refine', 'result': 'SUCCESS'},
        ],
    )
    prefix3 = builder._generate_output_prefix('phenix.real_space_refine', ctx3)
    assert prefix3 == 'rsr_002', f"Expected rsr_002, got {prefix3}"

    print("  PASSED")


def test_most_recent_file():
    """Test file selection prefers most recent."""
    print("Test: most recent file selection")

    builder = CommandBuilder()

    # Test numbered files
    files1 = [
        '/data/rsr_001_real_space_refined_000.pdb',
        '/data/rsr_001_real_space_refined_001.pdb',
        '/data/rsr_001_real_space_refined_002.pdb',
    ]
    result1 = builder._get_most_recent_file(files1)
    assert result1 == '/data/rsr_001_real_space_refined_002.pdb', f"Got {result1}"

    # Test refine files
    files2 = [
        '/data/refine_001_001.pdb',
        '/data/refine_002_001.pdb',
        '/data/refine_001_002.pdb',
    ]
    result2 = builder._get_most_recent_file(files2)
    # Should prefer highest last number
    assert '002' in result2, f"Expected file with 002, got {result2}"

    # Test empty list
    result3 = builder._get_most_recent_file([])
    assert result3 is None

    # Test single file
    result4 = builder._get_most_recent_file(['/data/model.pdb'])
    assert result4 == '/data/model.pdb'

    print("  PASSED")


def test_strategy_building():
    """Test strategy building with LLM hints."""
    print("Test: strategy building")

    builder = CommandBuilder()

    # Test with LLM strategy
    ctx1 = CommandContext(
        cycle_number=1,
        history=[],
        llm_strategy={'nproc': 8, 'simulated_annealing': True},
    )
    strategy1 = builder._build_strategy('phenix.refine', ctx1)
    assert strategy1.get('nproc') == 8
    assert strategy1.get('simulated_annealing') == True
    assert 'output_prefix' in strategy1  # Auto-added for refine

    # Test without LLM strategy
    ctx2 = CommandContext(
        cycle_number=2,
        history=[
            {'cycle_number': 1, 'program': 'phenix.real_space_refine', 'result': 'SUCCESS'},
        ],
    )
    strategy2 = builder._build_strategy('phenix.real_space_refine', ctx2)
    assert strategy2.get('output_prefix') == 'rsr_002'

    print("  PASSED")


def test_invariants_resolution():
    """Test invariant auto-fills resolution."""
    print("Test: invariants auto-fill resolution")

    builder = CommandBuilder()

    ctx = CommandContext(
        cycle_number=1,
        resolution=2.86,
    )

    files = {'model': '/data/model.pdb', 'map': '/data/map.ccp4'}
    strategy = {}

    files2, strategy2 = builder._apply_invariants(
        'phenix.real_space_refine', files, strategy, ctx
    )

    # Resolution should be auto-filled and rounded
    assert strategy2.get('resolution') == 2.9, f"Got {strategy2.get('resolution')}"

    print("  PASSED")


def test_invariants_rfree():
    """Test invariant adds R-free flags on first refinement."""
    print("Test: invariants R-free flags")

    builder = CommandBuilder()

    # First refinement should add R-free flags
    ctx1 = CommandContext(
        cycle_number=1,
        experiment_type='xray',
        history=[],
    )

    files, strategy = builder._apply_invariants(
        'phenix.refine', {}, {}, ctx1
    )
    assert strategy.get('generate_rfree_flags') == True

    # Second refinement should NOT add R-free flags
    # (rfree_mtz is locked after the first successful refine)
    ctx2 = CommandContext(
        cycle_number=3,
        experiment_type='xray',
        rfree_mtz='/path/to/refine_001.mtz',
        history=[
            {'cycle_number': 2, 'program': 'phenix.refine', 'result': 'SUCCESS'},
        ],
    )

    files2, strategy2 = builder._apply_invariants(
        'phenix.refine', {}, {}, ctx2
    )
    assert 'generate_rfree_flags' not in strategy2

    print("  PASSED")


def test_singleton():
    """Test get_command_builder() returns singleton."""
    print("Test: singleton pattern")

    builder1 = get_command_builder()
    builder2 = get_command_builder()

    assert builder1 is builder2

    print("  PASSED")


def test_compatibility_with_template_builder():
    """Test that CommandBuilder produces compatible output with TemplateBuilder."""
    print("Test: compatibility with TemplateBuilder")

    # Import TemplateBuilder
    try:
        from agent.template_builder import TemplateBuilder
    except ImportError:
        from libtbx.langchain.agent.template_builder import TemplateBuilder

    # Create both builders
    old_builder = TemplateBuilder(use_yaml=True)
    new_builder = CommandBuilder()

    # Test case: phenix.refine with explicit files
    files = {'model': '/data/model.pdb', 'mtz': '/data/data.mtz'}
    strategy = {'nproc': 4}

    old_cmd = old_builder.build_command('phenix.refine', files, strategy)

    # New builder needs context
    ctx = CommandContext(
        cycle_number=1,
        experiment_type='xray',
        history=[],
    )

    # For direct file specification, we need to use registry.build_command
    # since CommandBuilder.build() does file selection
    new_cmd = new_builder._registry.build_command('phenix.refine', files, strategy)

    # Commands should be equivalent (may have different ordering)
    old_parts = set(old_cmd.split())
    new_parts = set(new_cmd.split())

    assert old_parts == new_parts, f"Commands differ:\nOld: {old_cmd}\nNew: {new_cmd}"

    print("  PASSED")


def test_template_builder_delegation():
    """Test TemplateBuilder can delegate to CommandBuilder."""
    print("Test: TemplateBuilder delegation")

    try:
        from agent.template_builder import TemplateBuilder
    except ImportError:
        from libtbx.langchain.agent.template_builder import TemplateBuilder

    # Test with delegation disabled (default)
    builder = TemplateBuilder(use_yaml=True)
    assert builder.USE_NEW_BUILDER == False

    # Test that _get_command_builder works
    cmd_builder = builder._get_command_builder()
    assert cmd_builder is not None
    assert type(cmd_builder).__name__ == 'CommandBuilder'

    print("  PASSED")


def test_graph_nodes_feature_flag():
    """Test that graph_nodes has the new builder feature flag."""
    print("Test: graph_nodes feature flag")

    # Try to find graph_nodes.py in multiple locations
    import os

    # Location 1: Local agent/ directory (development)
    local_path = os.path.join(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
        'agent', 'graph_nodes.py'
    )

    # Location 2: Try to find via import (PHENIX environment)
    installed_path = None
    try:
        import libtbx.langchain.agent.graph_nodes as gn_module
        installed_path = gn_module.__file__
    except ImportError:
        pass

    # Use whichever exists
    graph_nodes_path = None
    if os.path.exists(local_path):
        graph_nodes_path = local_path
    elif installed_path and os.path.exists(installed_path):
        graph_nodes_path = installed_path

    if graph_nodes_path is None:
        print("  SKIPPED - graph_nodes.py not found")
        return

    with open(graph_nodes_path, 'r', encoding='utf-8') as f:
        source = f.read()

    # Check feature flag is defined
    assert 'USE_NEW_COMMAND_BUILDER' in source, "Feature flag not found"

    # Check new functions exist
    assert 'def _build_with_new_builder' in source, "_build_with_new_builder not found"
    assert 'def _fallback_with_new_builder' in source, "_fallback_with_new_builder not found"
    assert 'def _get_command_builder' in source, "_get_command_builder not found"

    # Check delegation is in place.  The delegation is now UNCONDITIONAL: the
    # legacy `if USE_NEW_COMMAND_BUILDER:` gate (and its dead False branch) was
    # removed, so build()/fallback() return the unified builders directly.
    assert 'return _build_with_new_builder(state)' in source, \
        "build() delegation to _build_with_new_builder not found"
    assert 'return _fallback_with_new_builder(state)' in source, \
        "fallback() delegation to _fallback_with_new_builder not found"

    print("  PASSED")


def test_llm_slot_alias_mapping():
    """
    Test that LLM slot names are correctly mapped to program input names.

    Bug fix: LLM might use 'data' but program expects 'mtz'.
    The slot alias mapping should handle this.

    Example scenario:
    - LLM requests: data=PredictAndBuild_0_overall_best_refinement.mtz
    - Program expects: data_mtz slot
    - Without alias mapping: LLM file is ignored, wrong file auto-selected
    - With alias mapping: LLM's file is correctly used
    """
    print("test_llm_slot_alias_mapping:", end=" ")

    builder = CommandBuilder()

    # Check SLOT_ALIASES exists
    assert hasattr(builder, 'SLOT_ALIASES'), "SLOT_ALIASES not found on CommandBuilder"

    # Verify key mappings
    aliases = builder.SLOT_ALIASES
    assert aliases.get("data") == "data_mtz", "data should map to data_mtz"
    assert aliases.get("mtz") == "data_mtz", "mtz should map to data_mtz"
    assert aliases.get("pdb") == "model", "pdb should map to model"
    assert aliases.get("seq_file") == "sequence", "seq_file should map to sequence"

    print("  PASSED")


def test_llm_data_slot_used_for_mtz():
    """
    Test that when LLM uses 'data' slot, the file is correctly used for 'mtz' input.

    This tests the actual file selection logic, not just the alias mapping.
    """
    print("test_llm_data_slot_used_for_mtz:", end=" ")

    import tempfile
    import shutil

    # Create temp directory with test files
    temp_dir = tempfile.mkdtemp()
    try:
        # Create test files
        model_file = os.path.join(temp_dir, "model.pdb")
        mtz_correct = os.path.join(temp_dir, "PredictAndBuild_0_overall_best_refinement.mtz")
        mtz_wrong = os.path.join(temp_dir, "PredictAndBuild_0_refinement_cycle_2.extended_r_free.mtz")

        for f in [model_file, mtz_correct, mtz_wrong]:
            with open(f, 'w', encoding='utf-8') as fh:
                fh.write("test")

        available_files = [model_file, mtz_correct, mtz_wrong]

        # Create context with LLM using 'data' slot
        context = CommandContext(
            cycle_number=1,
            experiment_type="xray",
            resolution=3.0,
            categorized_files={
                "model": [model_file],
                "data_mtz": [mtz_correct, mtz_wrong],
                "original_data_mtz": [mtz_correct, mtz_wrong],
            },
            best_files={"model": model_file, "data_mtz": mtz_correct},
            rfree_mtz=None,
            llm_files={
                "model": model_file,
                "data": mtz_correct,  # LLM uses 'data', maps to data_mtz
            },
            llm_strategy={},
        )

        builder = CommandBuilder()
        result = builder.build("phenix.refine", available_files, context)

        # The command should use the LLM's requested MTZ file
        assert result is not None, "Command generation failed"
        assert mtz_correct in result, \
            "LLM's requested MTZ not used. Got: %s" % result

        # Verify it didn't use the wrong file
        assert mtz_wrong not in result or mtz_correct in result, \
            "Wrong MTZ file used instead of LLM's choice"

        print("  PASSED")

    finally:
        shutil.rmtree(temp_dir)


def test_auto_fill_false_prevents_model_injection():
    """
    Test that auto_fill: false prevents map_to_model from getting a model auto-added.

    Bug: map_to_model is de novo model building - it should NOT auto-fill a model
    from available PDB files. The partial_model input has auto_fill: false.
    """
    print("test_auto_fill_false_prevents_model_injection:", end=" ")

    import tempfile
    import shutil

    temp_dir = tempfile.mkdtemp()
    try:
        # Create test files including a PDB that should NOT be auto-added
        map_file = os.path.join(temp_dir, "map.ccp4")
        seq_file = os.path.join(temp_dir, "seq.dat")
        pdb_file = os.path.join(temp_dir, "model.pdb")
        for f in [map_file, seq_file, pdb_file]:
            open(f, 'w', encoding='utf-8').close()

        available = [map_file, seq_file, pdb_file]
        builder = CommandBuilder()

        state = {
            "cycle_number": 1,
            "session_info": {
                "experiment_type": "cryoem",
                "best_files": {},
                "rfree_mtz": None,
            },
            "workflow_state": {
                "resolution": 2.9,
                "categorized_files": {
                    "full_map": [map_file],
                    "sequence": [seq_file],
                    "model": [pdb_file],
                },
                "state": "cryoem_initial",
            },
            "history": [],
            "corrected_files": {},
            "strategy": {"resolution": 2.9},
        }

        context = CommandContext.from_state(state)
        command = builder.build("phenix.map_to_model", available, context)

        assert command is not None, "Command should be generated"
        assert "model=" not in command and "partial_model=" not in command, \
            "map_to_model should NOT include model= or partial_model= (got: %s)" % command

    finally:
        shutil.rmtree(temp_dir)

    print("  PASSED")


def test_fuzzy_slot_match_map_to_full_map():
    """
    Test that LLM's 'map' slot fuzzy-matches to 'full_map' for map_to_model.

    Bug: LLM requests map=file.ccp4 but map_to_model has 'full_map' slot.
    Without fuzzy matching, the file is rejected and auto-selection takes over.
    """
    print("test_fuzzy_slot_match_map_to_full_map:", end=" ")

    import tempfile
    import shutil

    temp_dir = tempfile.mkdtemp()
    try:
        map_file = os.path.join(temp_dir, "map.ccp4")
        seq_file = os.path.join(temp_dir, "seq.dat")
        for f in [map_file, seq_file]:
            open(f, 'w', encoding='utf-8').close()

        available = [map_file, seq_file]
        builder = CommandBuilder()

        state = {
            "cycle_number": 1,
            "session_info": {
                "experiment_type": "cryoem",
                "best_files": {},
                "rfree_mtz": None,
            },
            "workflow_state": {
                "resolution": 2.9,
                "categorized_files": {
                    "full_map": [map_file],
                    "sequence": [seq_file],
                },
                "state": "cryoem_initial",
            },
            "history": [],
            "corrected_files": {
                "map": map_file,    # LLM requested "map"
                "sequence": seq_file,
            },
            "strategy": {"resolution": 2.9},
        }

        context = CommandContext.from_state(state)
        command = builder.build("phenix.map_to_model", available, context)

        assert command is not None, "Command should be generated"
        # The map file should be in the command (as bare positional since flag is "")
        assert "map.ccp4" in command, \
            "map.ccp4 should be in command via fuzzy match (got: %s)" % command

    finally:
        shutil.rmtree(temp_dir)

    print("  PASSED")


# =============================================================================
# RECOVERY LABEL TRANSLATION TESTS
# =============================================================================

def test_recovery_label_translation_xtriage():
    """Test recovery translates label for xtriage."""
    print("Test: recovery label translation for xtriage")

    builder = CommandBuilder()
    ctx = CommandContext(
        recovery_strategies={
            '/path/toxd.mtz': {
                'flags': {'scaling.input.xray_data.obs_labels': 'FTOXD3'},
                'program_scope': [],
                'reason': 'test',
                'selected_label': 'FTOXD3',
                'selected_label_pair': 'FTOXD3,SIGFTOXD3',
            }
        }
    )

    strategy = {}
    files = {'data_mtz': '/path/toxd.mtz'}
    result = builder._apply_recovery_strategies('phenix.xtriage', files, strategy, ctx)

    assert result.get('scaling.input.xray_data.obs_labels') == 'FTOXD3', \
        "xtriage should get scaling.input.xray_data.obs_labels=FTOXD3, got: %s" % result

    print("  PASSED")


def test_recovery_label_translation_refine():
    """Test recovery translates label for refine using miller_array.labels.name."""
    print("Test: recovery label translation for refine")

    builder = CommandBuilder()
    ctx = CommandContext(
        recovery_strategies={
            '/path/toxd.mtz': {
                'flags': {'scaling.input.xray_data.obs_labels': 'FTOXD3'},
                'program_scope': [],
                'reason': 'test',
                'selected_label': 'FTOXD3',
                'selected_label_pair': 'FTOXD3,SIGFTOXD3',
            }
        }
    )

    strategy = {}
    files = {'data_mtz': '/path/toxd.mtz'}
    result = builder._apply_recovery_strategies('phenix.refine', files, strategy, ctx)

    assert result.get('miller_array.labels.name') == 'FTOXD3', \
        "refine should get miller_array.labels.name=FTOXD3, got: %s" % result
    # Should NOT have the xtriage-specific parameter
    assert 'scaling.input.xray_data.obs_labels' not in result, \
        "refine should NOT get xtriage parameter"

    print("  PASSED")


def test_recovery_label_translation_unknown_program():
    """Test recovery skips label for programs not in DATA_LABEL_PARAMETERS."""
    print("Test: recovery label skipped for unknown program")

    builder = CommandBuilder()
    ctx = CommandContext(
        recovery_strategies={
            '/path/toxd.mtz': {
                'flags': {'scaling.input.xray_data.obs_labels': 'FTOXD3'},
                'program_scope': [],
                'reason': 'test',
                'selected_label': 'FTOXD3',
                'selected_label_pair': 'FTOXD3,SIGFTOXD3',
            }
        }
    )

    strategy = {}
    files = {'data_mtz': '/path/toxd.mtz'}
    result = builder._apply_recovery_strategies('phenix.some_new_program', files, strategy, ctx)

    # Programs not in DATA_LABEL_PARAMETERS should NOT get labels
    # (they handle labels internally, like autosol)
    assert 'obs_labels' not in result, \
        "unknown program should NOT get obs_labels (handles labels internally), got: %s" % result

    print("  PASSED")


def test_recovery_label_always_uses_main_label():
    """Test that recovery always uses main label, not the pair."""
    print("Test: recovery uses main label only (not pair)")

    builder = CommandBuilder()
    ctx = CommandContext(
        recovery_strategies={
            '/path/data.mtz': {
                'flags': {},
                'program_scope': [],
                'reason': 'test',
                'selected_label': 'I_CuKa',
                'selected_label_pair': 'I_CuKa,SIGI_CuKa,I_CuKa_minus,SIGI_CuKa_minus',
            }
        }
    )

    strategy = {}
    files = {'data_mtz': '/path/data.mtz'}

    # For refine - should use main label, not pair
    result = builder._apply_recovery_strategies('phenix.refine', files, strategy, ctx)
    assert result.get('miller_array.labels.name') == 'I_CuKa', \
        "Should use main label only, got: %s" % result

    print("  PASSED")


def test_recovery_empty_scope_applies_to_all():
    """Test that empty program_scope applies recovery to all programs."""
    print("Test: empty program_scope applies to all programs")

    builder = CommandBuilder()
    ctx = CommandContext(
        recovery_strategies={
            '/path/toxd.mtz': {
                'flags': {},
                'program_scope': [],
                'reason': 'test',
                'selected_label': 'FTOXD3',
                'selected_label_pair': 'FTOXD3,SIGFTOXD3',
            }
        }
    )

    files = {'data_mtz': '/path/toxd.mtz'}

    for prog in ['phenix.xtriage', 'phenix.refine', 'phenix.phaser']:
        strategy = {}
        result = builder._apply_recovery_strategies(prog, files, strategy, ctx)
        assert len(result) > 0, "Recovery should apply to %s" % prog

    print("  PASSED")


def test_recovery_scoped_programs_respected():
    """Test that non-empty program_scope limits recovery to listed programs."""
    print("Test: program_scope limits recovery")

    builder = CommandBuilder()
    ctx = CommandContext(
        recovery_strategies={
            '/path/toxd.mtz': {
                'flags': {},
                'program_scope': ['phenix.xtriage'],
                'reason': 'test',
                'selected_label': 'FTOXD3',
                'selected_label_pair': 'FTOXD3,SIGFTOXD3',
            }
        }
    )

    files = {'data_mtz': '/path/toxd.mtz'}

    # Should apply to xtriage
    result1 = builder._apply_recovery_strategies('phenix.xtriage', files, {}, ctx)
    assert len(result1) > 0, "Should apply to xtriage"

    # Should NOT apply to refine
    result2 = builder._apply_recovery_strategies('phenix.refine', files, {}, ctx)
    assert len(result2) == 0, "Should NOT apply to refine when scoped to xtriage"

    print("  PASSED")


def test_invariant_blocks_missing_resolution():
    """Test that step 3.5 blocks command when required resolution is missing."""
    print("Test: invariant blocks missing resolution")

    import tempfile
    import shutil

    temp_dir = tempfile.mkdtemp()
    try:
        # Create minimal files
        map_file = os.path.join(temp_dir, "map.ccp4")
        seq_file = os.path.join(temp_dir, "seq.dat")
        with open(map_file, 'w', encoding='utf-8') as f:
            f.write("mock")
        with open(seq_file, 'w', encoding='utf-8') as f:
            f.write("mock")

        builder = CommandBuilder()
        available = [map_file, seq_file]

        # No resolution in context
        state = {
            "session_info": {
                "experiment_type": "cryoem",
                "best_files": {"map": map_file, "sequence": seq_file},
            },
            "workflow_state": {
                "state": "cryoem_has_model",
                "categorized_files": {
                    "full_map": [map_file],
                    "sequence": [seq_file],
                },
            },
            "session_resolution": None,
            "history": [],
        }

        context = CommandContext.from_state(state)
        command = builder.build("phenix.map_to_model", available, context)

        assert command is None, \
            "Command should be blocked when resolution is missing, got: %s" % command
    finally:
        shutil.rmtree(temp_dir)

    print("  PASSED")


def test_autosol_partpdb_file_in_command():
    """
    Test that autosol command includes partpdb_file= for MR-SAD workflow.

    Bug: partial_model was selected correctly (Final files shows it) but
    build_command dropped it because the command template only had
    {data_mtz} and {sequence} placeholders - no {partial_model}.
    Files without placeholders in the template must still be appended
    using their flag from the YAML definition.
    """
    print("test_autosol_partpdb_file_in_command:", end=" ")

    import tempfile
    import shutil

    temp_dir = tempfile.mkdtemp()
    try:
        mtz_file = os.path.join(temp_dir, "7lw7.mtz")
        seq_file = os.path.join(temp_dir, "exoV_construct.seq")
        phaser_pdb = os.path.join(temp_dir, "PHASER.1.pdb")

        for f in [mtz_file, seq_file, phaser_pdb]:
            with open(f, 'w', encoding='utf-8') as fh:
                fh.write("test")

        available_files = [mtz_file, seq_file, phaser_pdb]

        context = CommandContext(
            cycle_number=3,
            experiment_type="xray",
            resolution=2.5,
            categorized_files={
                "data_mtz": [mtz_file],
                "sequence": [seq_file],
                "phaser_output": [phaser_pdb],
                "model": [phaser_pdb],
            },
            best_files={"data_mtz": mtz_file, "model": phaser_pdb},
            rfree_mtz=None,
            llm_files={
                "data": mtz_file,
                "model": phaser_pdb,
                "sequence": seq_file,
            },
            llm_strategy={"atom_type": "Fe", "sites": 4},
        )

        builder = CommandBuilder()
        result = builder.build("phenix.autosol", available_files, context)

        assert result is not None, "Command generation failed"
        assert "partpdb_file=" in result, \
            "autosol command missing partpdb_file= for MR-SAD. Got: %s" % result
        assert "PHASER.1.pdb" in result, \
            "autosol command missing PHASER.1.pdb. Got: %s" % result
        assert "autosol.data=" in result, \
            "autosol command missing data. Got: %s" % result
        assert "seq_file=" in result, \
            "autosol command missing sequence. Got: %s" % result

        print("  PASSED")

    finally:
        shutil.rmtree(temp_dir)


_AUTOBUILD_FILES = ("beta_blip.mtz", "beta.seq", "blip.seq", "picard_2.1.pdb",
                    "refine_001_001.pdb", "refine_001_001.mtz",
                    "refine_001_data.mtz")


def _autobuild_command(capabilities, llm_files=None, names=_AUTOBUILD_FILES,
                       best_files=None, directives=None, notes=None):
    """An AutoBuild command after MR and one refinement, as in the live run
    of 2026-12-06 (one sequence file for each of two chains), with file
    names in place of paths."""
    import shutil
    from tests.mr_fixtures import write_file as _write, plain_tmpdir
    from agent.workflow_state import _categorize_files
    d = plain_tmpdir()
    try:
        files = [_write(d, n) for n in names]
        p = dict((os.path.basename(f), f) for f in files)
        llm = None if llm_files is None else dict(
            (k, [p[n] for n in v] if isinstance(v, list) else p[v])
            for k, v in llm_files.items())
        context = CommandContext(
            cycle_number=5, experiment_type="xray", resolution=3.0,
            best_files=dict((k, p[v]) for k, v in (best_files or {}).items()),
            rfree_mtz=p["refine_001_data.mtz"],
            categorized_files=_categorize_files(files),
            workflow_state="xray_refined", history=[], llm_files=llm,
            llm_strategy=None, recovery_strategies=None,
            directives=directives or {}, log=lambda m: None,
            client_capabilities=capabilities)
        builder = CommandBuilder()
        cmd = builder.build("phenix.autobuild", files, context)
        if notes is not None:
            notes.extend(builder.get_user_notes())
        return " ".join(os.path.basename(w) if "=" not in w else
                        w.replace(d + os.sep, "") for w in (cmd or "").split())
    finally:
        shutil.rmtree(d)


def test_autobuild_every_sequence_file_with_capability():
    """
    AutoBuild gets every sequence file when the client can merge them.

    Live run 2026-12-06: beta.seq and blip.seq, one chain each.  AutoBuild
    reads one sequence file and was given beta.seq only.  For a client
    that declared merge_sequence_files the command now has one seq_file=
    for each file (the client merges them); any other client gets the
    command it got before.
    """
    print("test_autobuild_every_sequence_file_with_capability:", end=" ")
    merge = ["voyager_mr", "merge_sequence_files"]

    # clients without the capability: one file, the same one as before
    before = _autobuild_command(None)
    assert before.count("seq_file=") == 1, before
    for caps in ([], ["voyager_mr"], "merge_sequence_files", [None, 3],
                 {"merge_sequence_files": True}):
        assert _autobuild_command(caps) == before, (caps, before)

    # with it: both, the file chosen as before first
    cmd = _autobuild_command(merge)
    chosen = [w for w in before.split() if w.startswith("seq_file=")][0]
    other = "seq_file=beta.seq" if chosen.endswith("blip.seq") \
        else "seq_file=blip.seq"
    assert cmd == before.replace(chosen, "%s %s" % (chosen, other)), cmd

    # the LLM names one file (either slot name), or it is the best file
    for llm in ({"sequence": "beta.seq"}, {"seq_file": "beta.seq"}):
        cmd = _autobuild_command(merge, llm_files=llm)
        assert " seq_file=beta.seq seq_file=blip.seq " in cmd, cmd
    cmd = _autobuild_command(merge, best_files={"sequence": "beta.seq"})
    assert " seq_file=beta.seq seq_file=blip.seq " in cmd, cmd

    # the user chose one file (file_preferences) and the LLM names the
    # other: the command is the one a client without the capability
    # gets (one file; no other is added)
    chose = {"file_preferences": {"sequence": "beta.seq"}}
    for llm in (None, {"sequence": "blip.seq"}, {"sequence": "beta.seq"}):
        one = _autobuild_command(None, llm_files=llm, directives=chose)
        assert one.count("seq_file=") == 1, one
        assert _autobuild_command(
            merge, llm_files=llm, directives=chose) == one, (llm, one)

    # the LLM names both as a list: a client without the capability gets
    # the first only, as before; a capable client gets every file, a third
    # one included
    both = {"sequence": ["beta.seq", "blip.seq"]}
    for caps in (None, ["voyager_mr"]):
        cmd = _autobuild_command(caps, llm_files=both)
        assert cmd.count("seq_file=") == 1 and "seq_file=beta.seq" in cmd, cmd
    three = _AUTOBUILD_FILES + ("gamma.fa",)
    cmd = _autobuild_command(merge, llm_files=both, names=three)
    assert cmd.count("seq_file=") == 3, cmd
    assert " seq_file=beta.seq " in cmd and "seq_file=gamma.fa" in cmd, cmd
    assert cmd.index("seq_file=beta.seq") < cmd.index("seq_file=blip.seq")
    # the registry writes a list in full only for the slots it is told to
    from agent.program_registry import ProgramRegistry
    files = {"data_mtz": "d.mtz", "sequence": ["a.seq", "b.seq"]}
    cmd = ProgramRegistry().build_command("phenix.autobuild", dict(files))
    assert cmd.count("seq_file=") == 1 and "seq_file=a.seq" in cmd, cmd
    cmd = ProgramRegistry().build_command("phenix.autobuild", dict(files),
                                          list_slots=set(["sequence"]))
    assert "seq_file=a.seq seq_file=b.seq" in cmd, cmd

    # a file name with a space or a "+" is not added (the graph's
    # validation reads such a name in pieces)
    notes = []
    cmd = _autobuild_command(merge, llm_files={"sequence": "beta.seq"},
        names=_AUTOBUILD_FILES + ("chain C.seq", "chain+D.seq"), notes=notes)
    assert cmd.count("seq_file=") == 2 and "chain" not in cmd, cmd
    # each file left out is named to the user, and the graph puts the
    # notes into the warnings the client prints (once)
    assert len(notes) == 2, notes
    for name in ("chain C.seq", "chain+D.seq"):
        assert [n for n in notes if n.startswith(name + " is not given to "
                "phenix.autobuild as sequence")], (name, notes)
    from agent import graph_nodes

    class _Builder(object):
        def get_user_notes(self):
            return list(notes)
    state = graph_nodes._builder_notes_to_warnings(
        {"warnings": ["w"]}, _Builder())
    assert state["warnings"] == ["w"] + notes, state
    state = graph_nodes._builder_notes_to_warnings(state, _Builder())
    assert state["warnings"] == ["w"] + notes, state
    # nothing left out, or a client that does not merge: no note
    for caps, names in ((merge, _AUTOBUILD_FILES),
                        ([], _AUTOBUILD_FILES + ("chain C.seq",))):
        notes = []
        _autobuild_command(caps, llm_files={"sequence": "beta.seq"},
                           names=names, notes=notes)
        assert notes == [], notes
    from agent.command_builder import _PLAIN_FILE_PATH
    from agent.command_builder import read_whole_from_command
    for path, plain in (("/a/b-c/x_1.seq", True), ("C:\\a\\x.seq", True),
                        ("/a/O'Brien/x.seq", False), ("/a b/x.seq", False),
                        ("/a/x.pdb copies/y.seq", False)):
        assert bool(_PLAIN_FILE_PATH.match(path)) is plain, path
        if not plain:
            assert not read_whole_from_command(path), path
    # a ":" or a "\\" that is part of a name where the server runs: the
    # graph's validation finds "b.seq" in such a path
    for path, whole in (("/a/b-c/x_1.seq", True), ("/a.map/x_1.seq", True),
                        ("/a/x.dat", True), ("x.seq", True),
                        ("/a/chain:b.seq", False),
                        ("/a/chain\\b.seq", os.sep == "\\"),
                        ("C:\\a\\x.seq", os.sep == "\\"),
                        ("/a/x.pdb.d/y.dat", False)):
        assert read_whole_from_command(path) is whole, path

    # one sequence file: nothing to add
    one = tuple(n for n in _AUTOBUILD_FILES if n != "blip.seq")
    cmd = _autobuild_command(merge, names=one)
    assert cmd.count("seq_file=") == 1 and "seq_file=beta.seq" in cmd, cmd
    assert cmd == _autobuild_command(None, names=one)

    # a file the user excluded is not added
    cmd = _autobuild_command(merge, llm_files={"sequence": "beta.seq"},
        directives={"file_preferences": {"exclude": ["blip.seq"]}})
    assert cmd.count("seq_file=") == 1 and "blip.seq" not in cmd, cmd

    # a sequence file the user chose is the one used: no other is added
    cmd = _autobuild_command(merge,
        directives={"file_preferences": {"sequence": "blip.seq"}})
    assert cmd.count("seq_file=") == 1 and "seq_file=blip.seq" in cmd, cmd

    # the programs that read one sequence file are declared this way
    from knowledge.yaml_loader import load_programs
    declared = []
    for name, prog in load_programs().items():
        inputs = (prog or {}).get("inputs", {}) or {}
        for group in ("required", "optional"):
            for slot, slot_def in (inputs.get(group) or {}).items():
                if (slot_def or {}).get("multiple_with_capability"):
                    declared.append((name, slot,
                                     slot_def["multiple_with_capability"]))
    # (another program or slot may declare a capability too)
    for name in sorted(_ONE_SEQUENCE_FILE_PROGRAMS):
        assert (name, "sequence", "merge_sequence_files") in declared, \
            (name, declared)
    print("  PASSED")


# programs whose seq_file is one path (programs.yaml)
_ONE_SEQUENCE_FILE_PROGRAMS = (
    "phenix.autobuild", "phenix.autobuild_denmod", "phenix.autosol",
    "phenix.map_sharpening", "phenix.map_to_model",
    "phenix.predict_and_build", "phenix.resolve_cryo_em")


def test_one_sequence_file_programs_with_capability():
    """
    Every program that reads one sequence file gets every sequence file
    when the client can merge them, and one file otherwise.
    """
    print("test_one_sequence_file_programs_with_capability:", end=" ")
    import shutil
    from tests.mr_fixtures import write_file as _write, plain_tmpdir
    from agent.workflow_state import _categorize_files
    merge = ["voyager_mr", "merge_sequence_files"]
    d = plain_tmpdir()
    try:
        names = ("data.mtz", "beta.seq", "blip.seq", "model.pdb")
        files = [_write(d, n) for n in names]
        beta, blip = files[1], files[2]

        def context(capabilities):
            return CommandContext(
                cycle_number=2, experiment_type="xray", resolution=3.0,
                best_files={}, rfree_mtz=None,
                categorized_files=_categorize_files(files),
                workflow_state="xray_initial", history=[], llm_files=None,
                llm_strategy=None, recovery_strategies=None, directives={},
                log=lambda m: None, client_capabilities=capabilities)

        # the step that adds the files, for each program
        for program in _ONE_SEQUENCE_FILE_PROGRAMS:
            for capabilities, expected in ((None, beta), (["voyager_mr"], beta),
                                           (merge, [beta, blip])):
                builder = CommandBuilder()
                builder._list_slots = set()
                chosen = {"sequence": beta}
                builder._expand_capability_slots(
                    program, chosen, context(capabilities))
                assert chosen == {"sequence": expected}, (program, chosen)
                assert builder._list_slots == (
                    set(["sequence"]) if capabilities == merge else set())

        # the model's sequence that map_sharpening writes is not put
        # beside the user's files, and nothing is added to it
        written = _write(d, "seq_from_model.fa")
        files.append(written)
        for start, expected in ((beta, [beta, blip]), (written, written)):
            builder = CommandBuilder()
            builder._list_slots = set()
            chosen = {"sequence": start}
            builder._expand_capability_slots(
                "phenix.resolve_cryo_em", chosen, context(merge))
            assert chosen == {"sequence": expected}, chosen
        files.remove(written)

        # whole commands, each with the program's own flag
        for program, flag in (
                ("phenix.autosol", "seq_file="),
                ("phenix.map_sharpening", "seq_file="),
                ("phenix.predict_and_build", "input_files.seq_file=")):
            old = CommandBuilder().build(program, files, context(None))
            new = CommandBuilder().build(program, files, context(merge))
            assert old and old.count(flag) == 1, (program, old)
            first = [w for w in old.split() if w.startswith(flag)][0]
            other = flag + (blip if first.endswith("beta.seq") else beta)
            assert new == old.replace(first, "%s %s" % (first, other)), (
                program, new)
            assert CommandBuilder().build(
                program, files, context(["voyager_mr"])) == old
    finally:
        shutil.rmtree(d)
    print("  PASSED")


def test_autobuild_sequence_files_through_graph():
    """
    The graph's own BUILD and VALIDATE nodes keep both seq_file= arguments
    for a capable client (they build their own CommandContext from the
    request's session_info, and post-process the command).
    """
    print("test_autobuild_sequence_files_through_graph:", end=" ")
    import shutil
    from tests.mr_fixtures import write_file as _write, plain_tmpdir
    from agent import graph_nodes as gn

    def run(capabilities, more_files=(), sequence=None):
        saved = gn.USE_RULES_SELECTOR
        gn.set_rules_only_mode(True)
        d = plain_tmpdir()
        try:
            files = [_write(d, n) for n in _AUTOBUILD_FILES + more_files]
            history = [
                {"cycle_number": 1, "program": "phenix.xtriage",
                 "command": "phenix.xtriage beta_blip.mtz",
                 "result": "SUCCESS: done"},
                {"cycle_number": 2, "program": "phenix.voyager.picard",
                 "command": "phenix.voyager.picard beta_blip.mtz b.pdb",
                 "result": "SUCCESS: done"},
                {"cycle_number": 3, "program": "phenix.refine",
                 "command": "phenix.refine picard_2.1.pdb beta_blip.mtz",
                 "result": "SUCCESS: R-free 0.356",
                 "analysis": {"r_free": 0.356, "r_work": 0.277}}]
            session_info = {"experiment_type": "xray",
                            "client_protocol_version": 11}
            if capabilities is not None:
                session_info["client_capabilities"] = capabilities
            state = {"log_text": "", "history": history,
                     "available_files": files, "guidelines": "",
                     "user_advice": "", "session_resolution": 3.0,
                     "session_info": session_info,
                     "abort_on_red_flags": False, "abort_on_warnings": False,
                     "cycle_number": 4, "directives": {},
                     "bad_inject_params": {}}
            state = gn.perceive(state)
            assert "phenix.autobuild" in state["workflow_state"][
                "valid_programs"], state["workflow_state"]
            state = gn.plan(state)
            intent = dict(state.get("intent") or {})
            intent.update(program="phenix.autobuild", strategy={}, files={
                "sequence": os.path.join(d, sequence)} if sequence else {})
            state["intent"] = intent
            state = gn.build(state)
            state = gn.validate(state)
            assert not state.get("validation_error"), state.get(
                "validation_error")
            return (state.get("command") or "").replace(d + os.sep, "")
        finally:
            shutil.rmtree(d)
            gn.set_rules_only_mode(saved)

    old = run(None)
    assert old.startswith("phenix.autobuild "), old
    assert old.count("seq_file=") == 1, old
    assert run(["voyager_mr"]) == old
    new = run(["voyager_mr", "merge_sequence_files"])
    assert new.count("seq_file=") == 2, new
    assert "seq_file=beta.seq" in new and "seq_file=blip.seq" in new, new
    # sequence files whose names validation reads in pieces are not added:
    # the command passes validation, as it does without the capability
    if os.sep == "/":
        # (beta.seq is named as the sequence file, so that none of the
        # others is the one file that every client gets)
        odd = ("zeta:C.seq", "zeta\\D.seq", "zeta+E.seq", "zeta F.seq")
        merge = ["voyager_mr", "merge_sequence_files"]
        for capabilities in (None, merge):
            plain = run(capabilities, sequence="beta.seq")
            assert plain.count("seq_file=") == (2 if capabilities else 1)
            assert run(capabilities, more_files=odd,
                       sequence="beta.seq") == plain, plain
    print("  PASSED")


def _same_name_models(name):
    """Two folders under the current directory, each with a model.pdb."""
    import shutil
    work_dir = os.path.join(os.getcwd(), "tst_command_builder_" + name)
    if os.path.isdir(work_dir):
        shutil.rmtree(work_dir)
    models = []
    for sub in ("run_a", "run_b"):
        os.makedirs(os.path.join(work_dir, sub))
        model = os.path.join(work_dir, sub, "model.pdb")
        with open(model, 'w', encoding='utf-8') as fh:
            fh.write("test " + sub)
        models.append(model)
    return work_dir, models[0], models[1]


def _molprobity_command(requested, available_files, **kw):
    context = CommandContext(
        cycle_number=3, experiment_type="xray",
        categorized_files={"model": list(available_files)}, **kw)
    return CommandBuilder().build(
        "phenix.molprobity", available_files, context)


def test_requested_path_wins_over_same_basename():
    """
    A model requested by its full path is used even when another available
    file has the same basename (the basename lookup returned the last one).
    """
    print("test_requested_path_wins_over_same_basename:", end=" ")
    work_dir, model_a, model_b = _same_name_models("same_name")
    for available_files in ([model_a, model_b], [model_b, model_a]):
        for requested in (model_a, model_b):
            other = model_b if requested == model_a else model_a
            result = _molprobity_command(
                requested, available_files, llm_files={"model": requested})
            assert result is not None, "Command generation failed"
            assert requested in result and other not in result, \
                "Asked for %s, got: %s" % (requested, result)
            result = _molprobity_command(
                requested, available_files,
                directives={"file_preferences": {"model": requested}})
            assert result is not None, "Command generation failed"
            assert requested in result and other not in result, \
                "Preferred %s, got: %s" % (requested, result)
    # empty entries in the list of available files are passed over
    assert CommandBuilder()._correct_file_path(
        model_a, {"model.pdb": model_b}, [None, "", model_a]) == model_a
    print("  PASSED")


def test_requested_path_through_link_wins_over_same_basename():
    """The same file named through a linked folder is still that file."""
    print("test_requested_path_through_link_wins_over_same_basename:", end=" ")
    if os.name == "nt":
        print("  SKIPPED (no links)")
        return
    work_dir, model_a, model_b = _same_name_models("link")
    os.symlink(os.path.dirname(model_a), os.path.join(work_dir, "link_a"))
    requested = os.path.join(work_dir, "link_a", "model.pdb")
    result = _molprobity_command(
        requested, [model_a, model_b], llm_files={"model": requested})
    assert result is not None, "Command generation failed"
    assert model_a in result and model_b not in result, \
        "Asked for %s, got: %s" % (requested, result)
    print("  PASSED")


def test_bare_basename_still_resolves():
    """
    A bare file name, or a path that is not available, is still resolved by
    basename, to the last available file of that name when there are two.
    """
    print("test_bare_basename_still_resolves:", end=" ")
    work_dir, model_a, model_b = _same_name_models("bare")
    builder = CommandBuilder()
    for requested in ("model.pdb", os.path.join("/not/there", "model.pdb")):
        for available_files, expected in (
                ([model_a, model_b], model_b), ([model_a], model_a)):
            basename_to_path = {
                os.path.basename(f): f for f in available_files}
            found = builder._correct_file_path(
                requested, basename_to_path, available_files)
            assert found == expected, (requested, found, expected)
            result = _molprobity_command(
                requested, available_files, llm_files={"model": requested})
            assert result is not None and expected in result, result
    assert builder._correct_file_path(
        "other.pdb", {"model.pdb": model_a}, [model_a]) is None
    # a bare name is not taken to mean the copy in the current folder
    here = os.path.join(os.getcwd(), "model.pdb")
    with open(here, 'w', encoding='utf-8') as fh:
        fh.write("test here")
    try:
        found = builder._correct_file_path(
            "model.pdb", {"model.pdb": model_b}, [here, model_b])
        assert found == model_b, found
        found = builder._correct_file_path(
            here, {"model.pdb": model_b}, [here, model_b])
        assert found == here, found
    finally:
        os.remove(here)
    print("  PASSED")


def _label_recovery(label):
    return {'flags': {'scaling.input.xray_data.obs_labels': label},
            'program_scope': [], 'reason': 'test',
            'selected_label': label, 'selected_label_pair': label}


def test_recovery_labels_not_given_to_same_basename_file():
    """
    Labels recorded for one file are not applied to a different file that
    has the same basename, and that other file is not preferred as input.
    """
    print("test_recovery_labels_not_given_to_same_basename_file:", end=" ")
    builder = CommandBuilder()
    recorded = os.path.join(os.sep, "project", "run_a", "data.mtz")
    other = os.path.join(os.sep, "project", "run_b", "data.mtz")
    ctx = CommandContext(recovery_strategies={recorded: _label_recovery("I(+)")})
    builder._available_paths = {recorded, other}
    result = builder._apply_recovery_strategies(
        'phenix.xtriage', {'data_mtz': other}, {}, ctx)
    assert result == {}, "labels of %s given to %s: %s" % (
        recorded, other, result)
    result = builder._apply_recovery_strategies(
        'phenix.xtriage', {'data_mtz': recorded}, {}, ctx)
    assert result == {'scaling.input.xray_data.obs_labels': 'I(+)'}, result
    result = builder._apply_recovery_strategies(
        'phenix.xtriage', {'data_mtz': [other, recorded]}, {}, ctx)
    assert result == {'scaling.input.xray_data.obs_labels': 'I(+)'}, result
    builder = CommandBuilder()
    # input selection: the recorded file, whatever the order
    for available_files in ([other, recorded], [recorded, other]):
        ctx = CommandContext(
            experiment_type="xray", files_local=False,
            categorized_files={"data_mtz": list(available_files)},
            recovery_strategies={recorded: _label_recovery("I(+)")})
        command = builder.build("phenix.xtriage", available_files, ctx)
        assert command is not None, "Command generation failed"
        assert recorded in command and other not in command, command
        assert 'obs_labels="I(+)"' in command or \
            "obs_labels=I(+)" in command, command
    print("  PASSED")


def _new_work_dir(name):
    """A new folder under the current directory, with a name no other run
    has; it is removed when the process ends."""
    import atexit
    import shutil
    import tempfile
    work_dir = tempfile.mkdtemp(
        prefix="tst_command_builder_%s_" % name, dir=os.getcwd())
    atexit.register(shutil.rmtree, work_dir, True)
    return work_dir


def test_recovery_labels_follow_the_file_through_a_link():
    """
    The requested file is listed after a link to it with the same basename:
    the command names the file as requested and carries its labels.  A
    selected link to the recorded file gets the labels too; a different
    file with that basename does not.
    """
    print("test_recovery_labels_follow_the_file_through_a_link:", end=" ")
    if os.name == "nt":
        print("  SKIPPED (no links)")
        return
    work_dir = _new_work_dir("alias")
    paths = {}
    for sub in ("original", "different"):
        os.makedirs(os.path.join(work_dir, sub))
        paths[sub] = os.path.join(work_dir, sub, "data.mtz")
        with open(paths[sub], 'w', encoding='utf-8') as fh:
            fh.write("test " + sub)
    os.symlink(os.path.join(work_dir, "original"),
               os.path.join(work_dir, "alias"))
    original, different = paths["original"], paths["different"]
    alias = os.path.join(work_dir, "alias", "data.mtz")
    labels = {'scaling.input.xray_data.obs_labels': 'FP'}
    for available_files in ([alias, original], [original, alias],
                            [alias, original, different]):
        builder = CommandBuilder()
        found = builder._correct_file_path(
            original, {os.path.basename(f): f for f in available_files},
            available_files)
        assert found == original, (available_files, found)
        ctx = CommandContext(
            experiment_type="xray",
            categorized_files={"data_mtz": list(available_files)},
            llm_files={"data_mtz": original},
            recovery_strategies={original: _label_recovery("FP")})
        command = builder.build("phenix.xtriage", available_files, ctx)
        assert command is not None, "Command generation failed"
        assert original in command.split(), command
        assert "obs_labels=FP" in command or \
            'obs_labels="FP"' in command, command
    # the recorded path is not listed, a link to it and a different file
    # with its basename are: the link is used, in either order, and a
    # selected different file does not get the labels
    for available_files in ([different, alias], [alias, different]):
        builder = CommandBuilder()
        ctx = CommandContext(
            experiment_type="xray",
            categorized_files={"data_mtz": list(available_files)},
            recovery_strategies={original: _label_recovery("FP")})
        command = builder.build("phenix.xtriage", available_files, ctx)
        assert command is not None, "Command generation failed"
        assert alias in command.split() and different not in command, command
        assert "obs_labels=FP" in command or \
            'obs_labels="FP"' in command, command
        ctx = CommandContext(
            recovery_strategies={original: _label_recovery("FP")})
        for selected, expected in ((alias, labels), (different, {})):
            result = builder._apply_recovery_strategies(
                'phenix.xtriage', {'data_mtz': selected}, {}, ctx)
            assert result == expected, (available_files, selected, result)
    # the same with a link that has another file name
    renamed = os.path.join(work_dir, "different", "renamed.mtz")
    os.symlink(original, renamed)
    for available_files in ([different, renamed], [renamed, different]):
        builder = CommandBuilder()
        ctx = CommandContext(
            experiment_type="xray",
            categorized_files={"data_mtz": list(available_files)},
            recovery_strategies={original: _label_recovery("FP")})
        command = builder.build("phenix.xtriage", available_files, ctx)
        assert command is not None, "Command generation failed"
        assert renamed in command.split() and \
            different not in command.split(), command
        assert "obs_labels=FP" in command or \
            'obs_labels="FP"' in command, command
        ctx = CommandContext(
            recovery_strategies={original: _label_recovery("FP")})
        for selected, expected in ((renamed, labels), (different, {})):
            result = builder._apply_recovery_strategies(
                'phenix.xtriage', {'data_mtz': selected}, {}, ctx)
            assert result == expected, (available_files, selected, result)
    builder = CommandBuilder()
    builder._available_paths = {alias, original, different}
    ctx = CommandContext(recovery_strategies={original: _label_recovery("FP")})
    for selected, expected in (
            (original, labels), (alias, labels), (different, {})):
        result = builder._apply_recovery_strategies(
            'phenix.xtriage', {'data_mtz': selected}, {}, ctx)
        assert result == expected, (selected, result)
    print("  PASSED")


def test_files_in_categories():
    """CommandBuilder._files_in_categories: each file once, in the order
    of the categories; the caller's exclusion, the extensions and the
    exclude patterns each leave a file out."""
    print("Test: files_in_categories")
    builder = CommandBuilder()
    ctx = CommandContext(categorized_files={
        "half_map": ["/d/h1.mrc", "/d/h2.mrc", "/d/notes.txt"],
        "map": ["/d/h1.mrc", "/d/full.mrc", "/d/skip_me.mrc"],
    })
    found = builder._files_in_categories(
        ["half_map", "map", "absent"], [".mrc"], ["skip_me"], ctx,
        lambda f: f == "/d/h2.mrc")
    assert found == ["/d/h1.mrc", "/d/full.mrc"], found
    found = builder._files_in_categories(
        ["map", "half_map"], [".mrc", ".txt"], [], ctx, lambda f: False)
    assert found == ["/d/h1.mrc", "/d/full.mrc", "/d/skip_me.mrc",
                     "/d/h2.mrc", "/d/notes.txt"], found
    print("  PASSED")


def test_recovery_file_identity_is_checked_once():
    """Whether a recovery's file is among the available files is worked
    out once for a set of available files: the number of file comparisons
    in a build grows with the number of files, not with its square."""
    print("test_recovery_file_identity_is_checked_once:", end=" ")
    import agent.command_builder as cb
    work_dir = _new_work_dir("scan")
    available_files = []
    for i in range(40):
        path = os.path.join(work_dir, "data_%d.mtz" % i)
        with open(path, 'w', encoding='utf-8') as fh:
            fh.write("test %d" % i)
        available_files.append(path)
    recorded_here = os.path.join(work_dir, "recorded.mtz")
    with open(recorded_here, 'w', encoding='utf-8') as fh:
        fh.write("recorded")
    calls = []
    real = cb._is_same_existing_file
    def counted(path_1, path_2):
        calls.append(1)
        return real(path_1, path_2)
    cb._is_same_existing_file = counted
    try:
        for recorded in (os.path.join(os.sep, "not", "here", "old.mtz"),
                         recorded_here):
            del calls[:]
            ctx = CommandContext(
                experiment_type="xray", files_local=False,
                categorized_files={"data_mtz": list(available_files)},
                recovery_strategies={recorded: _label_recovery("FP")})
            command = CommandBuilder().build(
                "phenix.xtriage", available_files, ctx)
            assert command is not None, "Command generation failed"
            assert "obs_labels" not in command, command
            # (each file is compared directly as a candidate, and once
            # more when the recorded file exists here; 40 * 40 before)
            assert len(calls) <= 4 * len(available_files), (
                recorded, len(calls))
    finally:
        cb._is_same_existing_file = real
    print("  PASSED")


def test_recovery_file_answer_is_not_kept_for_the_next_build():
    """One builder used for two builds: whether a recovery's file is
    among the available files is worked out again for the second set of
    files."""
    print("test_recovery_file_answer_is_not_kept_for_the_next_build:",
          end=" ")
    recorded = os.path.join(os.sep, "project", "a", "data.mtz")
    other = os.path.join(os.sep, "project", "b", "data.mtz")
    builder = CommandBuilder()
    for available_files in ([recorded], [other]):
        ctx = CommandContext(
            experiment_type="xray", files_local=False,
            categorized_files={"data_mtz": list(available_files)},
            recovery_strategies={recorded: _label_recovery("I(+)")})
        command = builder.build("phenix.xtriage", available_files, ctx)
        assert command is not None, "Command generation failed"
        assert available_files[0] in command, command
        # first build: the recorded file itself; second build: the
        # recorded file is not available, so its basename decides
        assert "obs_labels=I(+)" in command or \
            'obs_labels="I(+)"' in command, command
    # and the other way round: once the recorded file is available,
    # another file with its basename does not get the labels
    builder = CommandBuilder()
    for available_files, expected in (([other], True),
                                      ([other, recorded], False)):
        ctx = CommandContext(
            experiment_type="xray", files_local=False,
            best_files={"data_mtz": other},
            categorized_files={"data_mtz": list(available_files)},
            recovery_strategies={recorded: _label_recovery("I(+)")})
        command = builder.build("phenix.xtriage", available_files, ctx)
        assert command is not None, "Command generation failed"
        assert other in command and recorded not in command, command
        assert ("obs_labels" in command) == expected, command
    print("  PASSED")


def test_is_same_existing_file():
    """_is_same_existing_file: one existing file under two names; never
    a missing file, and no error for a value that is not a path."""
    print("test_is_same_existing_file:", end=" ")
    import agent.command_builder as cb
    work_dir = _new_work_dir("same_file")
    one = os.path.join(work_dir, "one.mtz")
    two = os.path.join(work_dir, "two.mtz")
    for path in (one, two):
        with open(path, 'w', encoding='utf-8') as fh:
            fh.write("same text")
    def check(path_1, path_2, expected):
        got = cb._is_same_existing_file(path_1, path_2)
        assert got is expected, (path_1, path_2, got, expected)
    check(one, one, True)
    check(one, os.path.join(work_dir, ".", "one.mtz"), True)
    check(one, two, False)  # same bytes, two files
    gone = os.path.join(work_dir, "gone.mtz")
    check(one, gone, False)
    check(gone, gone, False)
    check(one, None, False)
    check(one, "name\0with_nul", False)
    if os.name != "nt":
        link = os.path.join(work_dir, "link.mtz")
        os.symlink(one, link)
        check(link, one, True)
        if hasattr(os, "geteuid") and os.geteuid() != 0:
            # the contents are not read
            os.chmod(one, 0)
            try:
                check(link, one, True)
            finally:
                os.chmod(one, 0o644)
    print("  PASSED")


def test_recovery_recorded_under_another_spelling_still_applies():
    """
    The recorded path is not among the available files (the same file under
    another absolute spelling, as through a link or a mount): the labels go
    to the available file with that basename, as before.
    """
    print("test_recovery_recorded_under_another_spelling_still_applies:",
          end=" ")
    recorded = os.path.join(os.sep, "net", "filer", "project", "data.mtz")
    available = os.path.join(os.sep, "home", "project", "data.mtz")
    unrelated = os.path.join(os.sep, "home", "project", "native.mtz")
    for available_files in ([available], [unrelated, available],
                            [available, unrelated]):
        ctx = CommandContext(
            experiment_type="xray", files_local=False,
            categorized_files={"data_mtz": list(available_files)},
            recovery_strategies={recorded: _label_recovery("I(+)")})
        command = CommandBuilder().build(
            "phenix.xtriage", available_files, ctx)
        assert command is not None, "Command generation failed"
        assert available in command and unrelated not in command, command
        assert "obs_labels=I(+)" in command or \
            'obs_labels="I(+)"' in command, command
    print("  PASSED")


def test_recovery_recorded_with_a_bare_name_still_applies():
    """A recovery recorded under a bare or relative file name is matched
    by basename as before."""
    print("test_recovery_recorded_with_a_bare_name_still_applies:", end=" ")
    builder = CommandBuilder()
    selected = os.path.join(os.sep, "project", "run_b", "data.mtz")
    for recorded in ("data.mtz", os.path.join("run_b", "data.mtz")):
        ctx = CommandContext(
            experiment_type="xray", files_local=False,
            categorized_files={"data_mtz": [selected]},
            recovery_strategies={recorded: _label_recovery("FP")})
        result = builder._apply_recovery_strategies(
            'phenix.xtriage', {'data_mtz': selected}, {}, ctx)
        assert result == {'scaling.input.xray_data.obs_labels': 'FP'}, result
        command = builder.build("phenix.xtriage", [selected], ctx)
        assert command is not None and "obs_labels" in command, command
    print("  PASSED")


def test_retry_after_ambiguous_labels_in_two_files():
    """
    From the error text to the retry command: the labels chosen for the
    retry and the file given to it belong together.
    """
    print("test_retry_after_ambiguous_labels_in_two_files:", end=" ")
    from agent.error_analyzer import ErrorAnalyzer
    native = os.path.join(os.sep, "project", "native.mtz")
    peak = os.path.join(os.sep, "project", "peak.mtz")
    log = "\n".join([
        "Sorry: Multiple equally suitable arrays of observed xray data found.",
        "", "Possible choices:",
        "  %s:FP,SIGFP" % native,
        "  %s:I(+),SIGI(+),I(-),SIGI(-)" % peak,
        "", "Please use scaling.input.xray_data.obs_labels",
        "to specify an unambiguous substring of the target label.", ""])
    expected = {"anomalous": (peak, "I(+)", native),
                "": (native, "FP", peak)}
    for advice in expected:
        recovery = ErrorAnalyzer().analyze(
            log, "phenix.xtriage", {"project_advice": advice}, None)
        assert recovery is not None
        ctx = CommandContext(
            experiment_type="xray", files_local=False,
            categorized_files={"data_mtz": [native, peak]},
            recovery_strategies={recovery.affected_file: {
                'flags': recovery.flags, 'program_scope': [],
                'reason': recovery.reason,
                'selected_label': recovery.selected_label,
                'selected_label_pair': recovery.selected_label_pair}})
        command = CommandBuilder().build(
            "phenix.xtriage", [native, peak], ctx)
        assert command is not None, "Command generation failed"
        data_file, label, other_file = expected[advice]
        assert recovery.selected_label == label, recovery.selected_label
        assert data_file in command and other_file not in command, command
        assert ('obs_labels=%s' % label in command or
                'obs_labels="%s"' % label in command), command
    print("  PASSED")


def test_retry_after_a_failed_refine_gets_a_new_prefix():
    """A refinement that stopped (for example on ambiguous data arrays)
    has left <prefix>_001.log, and phenix.refine does not start when a
    file of its output is there already: the retry gets a prefix that
    no earlier command of the program has.
    (Live run 2026-12-27: cycle 1 and its retry both had
    output.prefix=refine_001, and the retry stopped with "File exists
    already".)"""
    print("Test: retry_after_a_failed_refine_gets_a_new_prefix")
    builder = CommandBuilder()
    failed = ("FAILED: Sorry: Multiple equally suitable arrays of "
              "observed xray data found.")
    for program, base in (("phenix.refine", "refine"),
                          ("phenix.real_space_refine", "rsr")):
        def prefix(history):
            ctx = CommandContext(cycle_number=len(history) + 1,
                                 history=history)
            return builder._build_strategy(program, ctx)["output_prefix"]

        def run(cycle, number, result, form="output.prefix=%s_%03d"):
            return {"cycle_number": cycle, "program": program,
                    "command": "%s model.pdb data.mtz nproc=4 %s x=1" % (
                        program, form % (base, number)),
                    "result": result}
        assert prefix([]) == base + "_001"
        # the live run: the first run failed with prefix 001
        first = run(1, 1, failed)
        assert prefix([first]) == base + "_002", prefix([first])
        # a second failure, then a success, then one more run
        second = run(2, 2, "FAILED: Sorry: File exists already:")
        assert prefix([first, second]) == base + "_003"
        third = run(3, 3, "SUCCESS: R-free 0.25")
        assert prefix([first, second, third]) == base + "_004"
        # a failed run whose prefix came from elsewhere (the cycle
        # number): the number of the successful runs is kept when it
        # is free ...
        assert prefix([run(2, 2, failed)]) == base + "_001"
        # ... and passed over when it is not
        assert prefix([run(1, 1, "SUCCESS"), run(2, 2, failed)]) \
            == base + "_003"
        assert prefix([run(1, 1, "SUCCESS"), run(2, 12, failed)]) \
            == base + "_002"
        # the prefix in quotes, and as the last word of the command
        for form in ('output.prefix="%s_%03d"', "output.prefix='%s_%03d'"):
            assert prefix([run(1, 1, failed, form=form)]) == base + "_002", \
                form
        last = dict(first, command="%s m.pdb output.prefix=%s_001" % (
            program, base))
        assert prefix([last]) == base + "_002"
        # another prefix that only starts or ends like the number
        # leaves it free
        for form in ("output.prefix=%s_%03d_old", "output.prefix=%s_0%03d",
                     "output.prefix=my_%s_%03d",
                     'output.prefix="%s_%03d old"',
                     "output.prefix='%s_%03d old'"):
            assert prefix([run(1, 1, failed, form=form)]) == base + "_001", \
                form
        # only successful runs, as before: one more than their number
        assert prefix([run(1, 1, "SUCCESS"), run(2, 2, "SUCCESS: x")]) \
            == base + "_003"
        # commands of other programs, a prefix of another base, and
        # records without a command do not count
        other = "rsr" if base == "refine" else "refine"
        records = [
            {"cycle_number": 1, "program": "phenix.xtriage",
             "command": "phenix.xtriage output.prefix=%s_001" % base,
             "result": "FAILED: Sorry"},
            {"cycle_number": 2, "program": program, "result": failed,
             "command": "%s output.prefix=%s_001" % (program, other)},
            {"cycle_number": 3, "program": program, "result": failed},
            {"cycle_number": 4, "program": program, "result": failed,
             "command": None},
            "not a record"]
        assert prefix(records) == base + "_001", prefix(records)
    print("  PASSED")


def test_same_refinement_with_a_new_prefix_is_still_a_repeat():
    """A refinement that failed and is built again unchanged gets a new
    output prefix; the guards against repeating a failed command (the
    session's, the validation step's and the fallback's) still see it
    as a repeat.  Where the failure names the prefix (an output file
    that exists already), a new prefix is the remedy and no repeat."""
    print("Test: same_refinement_with_a_new_prefix_is_still_a_repeat")
    from agent.command_builder import (
        without_output_prefix, output_prefixes, failed_before)
    from agent.session import AgentSession
    from agent import graph_nodes
    failed = ("phenix.refine model.pdb  data.mtz "
              "output.prefix=refine_001 nproc=4")
    again = "phenix.refine model.pdb data.mtz output.prefix=refine_002 nproc=4"
    changed = again + " miller_array.labels.name=IMEAN"
    assert without_output_prefix(failed) == \
        "phenix.refine model.pdb data.mtz nproc=4"
    for form in ('output.prefix="refine 1"', "prefix='r 2'", "prefix=x"):
        assert without_output_prefix("phenix.refine a.pdb %s" % form) \
            == "phenix.refine a.pdb", form
    # (one pattern finds the setting and takes it out; a name that
    # only contains the word stays)
    for form, values in (("output_prefix=refine_001", ["refine_001"]),
                         ("output.prefix='r 2'", ["r 2"]),
                         ("job_prefixes=3", []), ("myprefix=3", ["3"])):
        assert sorted(output_prefixes("p a.pdb %s" % form)) == values, form
        assert (without_output_prefix("p a.pdb %s" % form) == "p a.pdb") \
            == bool(values), form
    history = [
        {"cycle_number": 1, "program": "phenix.xtriage",
         "result": "SUCCESS: ok", "command": "phenix.xtriage data.mtz"},
        {"cycle_number": 2, "program": "phenix.refine",
         "result": "FAILED: Sorry: x", "command": failed},
        {"cycle_number": 3, "program": "phenix.refine", "result": "FAILED"},
        "not a record"]
    assert failed_before(again, history) is history[1]
    assert failed_before(failed, history) is history[1]
    assert failed_before(changed, history) is None
    assert failed_before(None, history) is None
    # a cycle that has no result yet is no failure; one whose outcome
    # is in "status" is read like one with a "result"
    unfinished = {"cycle_number": 4, "program": "phenix.refine",
                  "command": failed}
    assert failed_before(again, [unfinished]) is None
    assert failed_before(again, [dict(unfinished, result="")]) is None
    assert failed_before(
        again, [dict(unfinished, status="FAILED: Sorry: x")]) is not None
    assert failed_before(
        again, [dict(unfinished, status="SUCCESS: ok")]) is None
    # a run that completed is no failed command: a later refinement
    # with the same settings and the next prefix is not a repeat here
    done = [dict(history[1], result="SUCCESS: R-free 0.25")]
    assert failed_before(again, done) is None
    session = AgentSession.__new__(AgentSession)
    session.data = {"cycles": history[:3]}
    assert session.is_duplicate_command(again) == (True, 2, True)
    assert session.is_duplicate_command(changed)[0] is False
    session.data = {"cycles": done}
    assert session.is_duplicate_command(again)[0] is False
    # the failure was the prefix itself: the same command with a new
    # prefix is the remedy; with the old one it is the failure again
    exists = [dict(history[1], result="FAILED: Sorry: File exists "
                   "already: refine_001_001.log")]
    assert failed_before(again, exists) is None
    assert failed_before(failed, exists) is exists[0]
    session.data = {"cycles": exists}
    assert session.is_duplicate_command(again)[0] is False
    assert session.is_duplicate_command(failed) == (True, 2, True)
    # (a failure that only names the prefix, in the name of its log
    # file or as a word of its message, is not that case: the same
    # command with a new prefix fails the same way.  Nor is one of a
    # program whose entry has no such message)
    for result in ("FAILED: Sorry: bad parameter; see refine_001_001.log "
                   "for details",
                   "FAILED: Sorry: refine_001: unknown parameter xyz"):
        named = [dict(history[1], result=result)]
        assert failed_before(again, named) is named[0], result
        session.data = {"cycles": named}
        assert session.is_duplicate_command(again) == (True, 2, True)
    other = [dict(exists[0], program="phenix.xtriage")]
    assert failed_before(again, other) is other[0]
    # (nor is a file that exists already and is not of the prefix)
    another = [dict(history[1], result="FAILED: Sorry: File exists "
                    "already: other.mtz")]
    assert failed_before(again, another) is another[0]
    # the same rule for phenix.real_space_refine, in its own words
    rsr = "phenix.real_space_refine m.pdb map.ccp4 output.prefix=rsr_%03d"
    in_use = [{"cycle_number": 2, "program": "phenix.real_space_refine",
               "command": rsr % 1, "result": "FAILED: Sorry: "
               "rsr_001_real_space_refined.pdb already exists"}]
    assert failed_before(rsr % 2, in_use) is None
    assert failed_before(rsr % 1, in_use) is in_use[0]
    assert failed_before(rsr % 2, [dict(
        in_use[0], result="FAILED: Sorry: bad parameter")]) is not None
    # records the session does not count are not counted here either
    for program in ("CRASH", ""):
        assert failed_before(again, [dict(history[1], program=program)]) \
            is None
    # the validation step of the graph
    def validated(command, records, strategy=None):
        return graph_nodes.validate({
            "command": command, "history": records,
            "available_files": ["model.pdb", "data.mtz"],
            "intent": {"program": "phenix.refine",
                       "strategy": strategy or {}}}).get("validation_error")
    third = again.replace("refine_002", "refine_003")
    twice = [history[1], dict(history[1], cycle_number=3, command=again)]
    assert "failed in cycles 2, 3" in str(validated(third, twice))
    assert "failed cycle 2" in str(
        validated(again, history[1:2], {"nproc": 4}))
    assert validated(again, history[1:2], {"wxc_scale": 0.5}) is None
    assert validated(changed, twice) is None
    assert validated(again, exists, {"nproc": 4}) is None
    # (a run that completed and has another prefix is no duplicate)
    assert validated(again, done) is None
    assert "successful cycle" in str(validated(failed, done))
    print("  PASSED")


def test_the_fallback_does_not_repeat_a_failed_refinement():
    """The fallback compares whole commands, and the refinement it
    builds again after a failure has a new output prefix: the shared
    check (failed_before) keeps it from offering that refinement
    again."""
    print("Test: the_fallback_does_not_repeat_a_failed_refinement")
    import shutil
    import tempfile
    from agent import graph_nodes
    from agent.command_builder import failed_before, without_output_prefix
    folder = tempfile.mkdtemp(prefix="fallback repeat ")
    saved = graph_nodes.USE_RULES_SELECTOR
    try:
        graph_nodes.set_rules_only_mode(True)
        files = []
        for name in ("data.mtz", "PHASER.1.pdb", "seq.fa"):
            path = os.path.join(folder, name)
            with open(path, "w", encoding="utf-8") as f:
                f.write("".join(
                    "ATOM  %5d  CA  ALA A%4d    %8.3f%8.3f%8.3f  1.00 20.00"
                    "           C\n" % (i, i, 3.8 * i % 50, 1.5 * i % 40,
                                        2.0 * i % 30) for i in range(1, 201))
                    if name.endswith(".pdb") else "x\n")
            files.append(path)

        def offered(failed_commands):
            history = [
                {"cycle_number": 1, "program": "phenix.xtriage",
                 "command": "phenix.xtriage data.mtz",
                 "result": "SUCCESS: done"},
                {"cycle_number": 2, "program": "phenix.phaser",
                 "command": "phenix.phaser data.mtz m.pdb",
                 "result": "SUCCESS: TFZ=20 LLG=900",
                 "output_files": [files[1]]}]
            for command in failed_commands:
                history.append(
                    {"cycle_number": len(history) + 1,
                     "program": "phenix.refine", "command": command,
                     "result": "FAILED: Sorry: bad parameter"})
            state = graph_nodes.perceive({
                "log_text": "", "available_files": files, "guidelines": "",
                "user_advice": "", "session_resolution": 3.0,
                "session_info": {
                    "experiment_type": "xray",
                    "mtz_rfree_map": {"data.mtz": True},
                    "force_retry_program":
                        "phenix.refine" if failed_commands else None,
                    "best_files": {"model": files[1],
                                   "data_mtz": files[0]}},
                "abort_on_red_flags": False, "abort_on_warnings": False,
                "cycle_number": len(history) + 1, "directives": {},
                "bad_inject_params": {}, "history": history})
            return graph_nodes.fallback(state).get("command") or ""
        first = offered([])
        assert first.startswith("phenix.refine "), first
        again = offered([first])
        # (the builder gives the refinement a new prefix, so the
        # fallback's comparison of whole commands does not see it)
        assert again.startswith("phenix."), again
        assert again != first, again
        assert without_output_prefix(again) \
            != without_output_prefix(first), again
        assert failed_before(again, [
            {"program": "phenix.refine", "command": first,
             "result": "FAILED: Sorry: bad parameter"}]) is None, again
    finally:
        graph_nodes.set_rules_only_mode(saved)
        shutil.rmtree(folder, ignore_errors=True)
    print("  PASSED")


def test_xtriage_choice_is_not_passed_on_to_refine():
    """
    phenix.xtriage is retried with the anomalous array of the file,
    and phenix.autosol gets it too; a later phenix.refine gets the
    array that the request asks for.  The same with an error message
    that the client has cut before the name of the parameter.
    """
    print("test_xtriage_choice_is_not_passed_on_to_refine:", end=" ")
    from agent.error_analyzer import ErrorAnalyzer
    data = os.path.join(os.sep, "project", "data.mtz")
    model = os.path.join(os.sep, "project", "model.pdb")
    log = "\n".join([
        "Sorry: Multiple equally suitable arrays of observed xray data found.",
        "", "Possible choices:",
        "  %s:IMEAN,SIGIMEAN" % data,
        "  %s:I(+),SIGI(+),I(-),SIGI(-)" % data,
        "", "Please use scaling.input.xray_data.obs_labels",
        "to specify an unambiguous substring of the target label.", ""])
    cut = log[:log.index("Please use")]
    seq = os.path.join(os.sep, "project", "seq.fa")
    for advice, refine_label, text in (
            ("Solve it by SAD.", "I(+)", log),
            ("", "IMEAN", log),
            ("Solve the structure.", "IMEAN", cut),
            ("Refine the model.", "IMEAN", cut),
            ("Refine the model.", "IMEAN", log)):
        recovery = ErrorAnalyzer().analyze(
            text, "phenix.xtriage", {"project_advice": advice}, None)
        # as the session stores it (session.set_recovery_strategy)
        stored = {recovery.affected_file: {
            'flags': recovery.flags, 'program_scope': [],
            'reason': recovery.reason,
            'selected_label': recovery.selected_label,
            'selected_label_pair': recovery.selected_label_pair}}
        ctx = CommandContext(
            experiment_type="xray", files_local=False,
            categorized_files={"data_mtz": [data], "model": [model],
                               "sequence": [seq]},
            recovery_strategies=stored)
        command = CommandBuilder().build("phenix.xtriage", [data], ctx)
        assert ('scaling.input.xray_data.obs_labels=I(+)' in command or
                'scaling.input.xray_data.obs_labels="I(+)"' in command), (
                    advice, command)
        command = CommandBuilder().build("phenix.autosol", [data, seq], ctx)
        assert ('autosol.input.xray_data.obs_labels=I(+)' in command or
                'autosol.input.xray_data.obs_labels="I(+)"' in command), (
                    advice, command)
        command = CommandBuilder().build(
            "phenix.refine", [model, data], ctx)
        assert ('labels.name=%s' % refine_label in command or
                'labels.name="%s"' % refine_label in command), command
    # phenix.refine stops first: it is retried with the array the
    # request asks for; xtriage and autosol still get the anomalous one
    refine_log = log.replace("scaling.input.xray_data.obs_labels",
                             "miller_array.labels.name")
    recovery = ErrorAnalyzer().analyze(
        refine_log, "phenix.refine", {"project_advice": ""}, None)
    ctx.recovery_strategies = {recovery.affected_file: {
        'flags': recovery.flags, 'program_scope': [],
        'reason': recovery.reason,
        'selected_label': recovery.selected_label,
        'selected_label_pair': recovery.selected_label_pair}}
    for program, files, expected in (
            ("phenix.refine", [model, data], "labels.name=IMEAN"),
            ("phenix.xtriage", [data],
             "scaling.input.xray_data.obs_labels=I(+)"),
            ("phenix.autosol", [data, seq],
             "autosol.input.xray_data.obs_labels=I(+)")):
        command = CommandBuilder().build(program, files, ctx)
        assert expected in command.replace('"', ''), (program, command)
    stored = ctx.recovery_strategies
    # a stored recovery whose flags name no parameter of the program,
    # or that has none: the stored label, as before
    for flags in ({"other.parameter": "X"}, None, {}):
        stored[recovery.affected_file]['flags'] = flags
        command = CommandBuilder().build("phenix.xtriage", [data], ctx)
        assert ('obs_labels=IMEAN' in command or
                'obs_labels="IMEAN"' in command), (flags, command)
    print("  PASSED")


def run_all_tests():
    """Run all tests with fail-fast behavior (cctbx style)."""
    from tests.tst_utils import run_tests_with_fail_fast
    run_tests_with_fail_fast()


if __name__ == "__main__":
    run_all_tests()
