"""Tests for the reduce1/reduce2 switch in mmtbx.hydrogens (Stage 1 infrastructure).

Covers the in-process reduce2 hydrogen engine (place_and_optimize_hydrogens), the
central add_hydrogens() dispatcher and its USE_OLD_REDUCE switch variable, the legacy
reduce1 path, get_nqh_flips_reduce2() (decision-only NQH flip extraction), and the
clashscore2 delegation refactor.
See docs/superpowers/plans/2026-06-03-reduce2-switch.md.
"""
from __future__ import absolute_import, division, print_function
from mmtbx import hydrogens as reduce_switch
from iotbx.data_manager import DataManager
from libtbx.utils import null_out, Sorry
from mmtbx.rotamer import nqh
from libtbx import group_args
from collections import Counter

# Small 3-residue peptide, no hydrogens.
pdb_str = """\
CRYST1   20.000   20.000   20.000  90.00  90.00  90.00 P 1
ATOM      1  N   GLY A   1       8.000   8.000   8.000  1.00 10.00           N
ATOM      2  CA  GLY A   1       9.000   8.000   8.000  1.00 10.00           C
ATOM      3  C   GLY A   1       9.500   9.400   8.000  1.00 10.00           C
ATOM      4  O   GLY A   1       8.800  10.400   8.000  1.00 10.00           O
ATOM      5  N   SER A   2      10.800   9.500   8.000  1.00 10.00           N
ATOM      6  CA  SER A   2      11.500  10.800   8.000  1.00 10.00           C
ATOM      7  C   SER A   2      13.000  10.600   8.000  1.00 10.00           C
ATOM      8  O   SER A   2      13.500   9.500   8.000  1.00 10.00           O
ATOM      9  CB  SER A   2      11.200  11.700   9.200  1.00 10.00           C
ATOM     10  OG  SER A   2      11.800  12.950   9.000  1.00 10.00           O
ATOM     11  N   ALA A   3      13.700  11.700   8.000  1.00 10.00           N
ATOM     12  CA  ALA A   3      15.150  11.700   8.000  1.00 10.00           C
ATOM     13  C   ALA A   3      15.700  13.100   8.000  1.00 10.00           C
ATOM     14  O   ALA A   3      15.000  14.100   8.000  1.00 10.00           O
ATOM     15  CB  ALA A   3      15.650  10.950   9.230  1.00 10.00           C
TER
END
"""

def _h_count(model):
  es = model.get_hierarchy().atoms().extract_element()
  return sum(1 for e in es if e.strip() in ("H", "D"))

def model_from_str(s):
  dm = DataManager(['model'])
  dm.process_model_str("test.pdb", s)
  m = dm.get_model()
  m.add_crystal_symmetry_if_necessary()
  return m

def test_adds_hydrogens():
  """Engine place_and_optimize_hydrogens() adds hydrogens to an H-less model."""
  model = model_from_str(pdb_str)
  assert _h_count(model) == 0
  out = reduce_switch.place_and_optimize_hydrogens(
    model=model, do_flips=False, nuclear=False, log=null_out())
  assert _h_count(out) > 0, _h_count(out)
  print("test_adds_hydrogens OK")

def test_dispatcher_explicit_reduce2():
  """add_hydrogens(old=False) routes to reduce2 and returns an H-bearing model."""
  out = reduce_switch.add_hydrogens(
    model=model_from_str(pdb_str), old=False, log=null_out())
  assert _h_count(out) > 0
  print("test_dispatcher_explicit_reduce2 OK")

def test_dispatcher_default_uses_switch():
  """add_hydrogens(old=None) honors the USE_OLD_REDUCE switch variable (here -> reduce2)."""
  # old=None must read mmtbx.hydrogens.USE_OLD_REDUCE (the single switch).
  saved = reduce_switch.USE_OLD_REDUCE
  try:
    reduce_switch.USE_OLD_REDUCE = False
    out = reduce_switch.add_hydrogens(
      model=model_from_str(pdb_str), old=None, log=null_out())
    assert _h_count(out) > 0          # routed to reduce2
  finally:
    reduce_switch.USE_OLD_REDUCE = saved
  print("test_dispatcher_default_uses_switch OK")

def test_dispatcher_reduce1():
  """add_hydrogens(old=True) routes to the legacy molprobity.reduce path (skipped if absent)."""
  import libtbx.load_env
  if not libtbx.env.has_module(name="reduce"):
    print("reduce module missing, skipping reduce1 path test")
    return
  out = reduce_switch.add_hydrogens(
    model=model_from_str(pdb_str), old=True, log=null_out())
  assert _h_count(out) > 0
  print("test_dispatcher_reduce1 OK")

def _h_restrained_model(model):
  # Produce an H-bearing, restraints-carrying model (what get_nqh_flips_reduce2 expects).
  from mmtbx.hydrogens import reduce_hydrogen
  o = reduce_hydrogen.place_hydrogens(model=model, keep_existing_H=False); o.run()
  m = o.get_model()
  p = reduce_hydrogen.get_reduce_pdb_interpretation_params(False)
  p.pdb_interpretation.flip_symmetric_amino_acids = False
  m.get_hierarchy().sort_atoms_in_place(); m.get_hierarchy().atoms().reset_serial()
  m.process(make_restraints=True, pdb_interpretation_params=p)
  return m

def test_get_nqh_flips_requires_h():
  """get_nqh_flips_reduce2() refuses an H-less model -- it never silently adds H."""
  # Design rule: the function must NOT add H; it requires an H-bearing model.
  m = model_from_str(pdb_str)            # no hydrogens
  try:
    reduce_switch.get_nqh_flips_reduce2(m)
  except AssertionError:
    print("test_get_nqh_flips_requires_h OK")
    return
  raise RuntimeError("expected AssertionError for an H-less model")

def test_get_nqh_flips_detects_flip():
  """get_nqh_flips_reduce2() flags a backwards ASN, in flip_selected() key format,
  without mutating the input model (decision-only, atom-preserving)."""
  import os, libtbx.load_env
  p = libtbx.env.find_in_repositories(
    relative_path="phenix_regression/mmtbx/ions/3zu8.pdb", test=os.path.isfile)
  if p is None:
    print("3zu8.pdb not found, skipping flip-detection test"); return
  dm = DataManager(['model']); dm.process_model_file(p)
  m = dm.get_model(); m.add_crystal_symmetry_if_necessary()
  # Force a backwards ASN by swapping OD1/ND2 so reduce2 wants to flip it back.
  h = m.get_hierarchy()
  for rg in h.residue_groups():
    for ag in rg.atom_groups():
      if ag.resname.strip() == "ASN":
        ad = {a.name.strip(): a for a in ag.atoms()}
        if "OD1" in ad and "ND2" in ad:
          ad["OD1"].xyz, ad["ND2"].xyz = ad["ND2"].xyz, ad["OD1"].xyz
  m.set_sites_cart(h.atoms().extract_xyz())
  hm = _h_restrained_model(m)
  n_before = hm.get_number_of_atoms()
  user_mods, atom_notes, score_dict = reduce_switch.get_nqh_flips_reduce2(hm)
  assert hm.get_number_of_atoms() == n_before, "input model must not be mutated"
  assert any("ASN" in k for k in user_mods), user_mods
  assert atom_notes == [] and score_dict == {}
  print("test_get_nqh_flips_detects_flip OK:", user_mods)

def test_clashscore2_delegates():
  """clashscore2.check_and_add_hydrogen still adds H / returns changed=True after
  being refactored to delegate to place_and_optimize_hydrogens (no behavior change)."""
  # Pins clashscore2.check_and_add_hydrogen behavior: an H-less model gets H added
  # and changed=True. Must hold both before and after the delegation refactor.
  from mmtbx.validation import clashscore2
  probe_phil = reduce_switch.default_probe_phil()
  out_model, changed = clashscore2.check_and_add_hydrogen(
    probe_parameters=probe_phil, data_manager_model=model_from_str(pdb_str),
    nuclear=False, keep_hydrogens=True, do_flips=False, log=null_out())
  assert changed is True
  assert _h_count(out_model) > 0
  print("test_clashscore2_delegates OK")

# Same peptide plus an unknown ligand (UNL). mon_lib_query returns None for this
# residue name, so reduce2 records it in no_H_placed_mlq -- which is what the
# missing-restraints handling keys off. (Many made-up 3-letter codes resolve to
# some monomer entry instead and would not exercise this path at all.)
pdb_str_unknown_ligand = pdb_str.replace("TER\nEND\n", "") + """\
HETATM   16  C1  UNL B   1      15.000   5.000   5.000  1.00 20.00           C
HETATM   17  C2  UNL B   1      16.400   5.000   5.000  1.00 20.00           C
HETATM   18  O1  UNL B   1      17.100   6.100   5.000  1.00 20.00           O
TER
END
"""

def test_clashscore2_ignore_missing_restraints():
  """check_and_add_hydrogen aborts on a restraint-less ligand by default, and
  continues best-effort when ignore_missing_restraints=True.

  Pins the plumbing of ignore_missing_restraints through to
  place_and_optimize_hydrogens(raise_on_missing=...). The 2-tuple return shape is
  unchanged on both paths.
  """
  from mmtbx.validation import clashscore2
  from libtbx.utils import Sorry
  probe_phil = reduce_switch.default_probe_phil()

  # Default: the ligand with no restraints aborts the whole run.
  try:
    clashscore2.check_and_add_hydrogen(
      probe_parameters=probe_phil,
      data_manager_model=model_from_str(pdb_str_unknown_ligand),
      nuclear=False, keep_hydrogens=True, do_flips=False, log=null_out())
  except Sorry as e:
    assert "Restraints were not found" in str(e), str(e)
  else:
    raise AssertionError("expected Sorry for a ligand with no restraints when "
                         "ignore_missing_restraints=False")

  # Best-effort: completes, still returns the 2-tuple, and the rest of the model
  # still gets hydrogens.
  out_model, changed = clashscore2.check_and_add_hydrogen(
    probe_parameters=probe_phil,
    data_manager_model=model_from_str(pdb_str_unknown_ligand),
    nuclear=False, keep_hydrogens=True, do_flips=False,
    ignore_missing_restraints=True, log=null_out())
  assert changed is True
  assert _h_count(out_model) > 0
  print("test_clashscore2_ignore_missing_restraints OK")

def _make_all_asn_backwards(hierarchy):
  """Swap OD1/ND2 on every ASN so reduce wants to flip them back. Returns count."""
  n = 0
  for rg in hierarchy.residue_groups():
    for ag in rg.atom_groups():
      if ag.resname.strip() == "ASN":
        ad = {a.name.strip(): a for a in ag.atoms()}
        if "OD1" in ad and "ND2" in ad:
          ad["OD1"].xyz, ad["ND2"].xyz = ad["ND2"].xyz, ad["OD1"].xyz
          n += 1
  return n

def test_flip_nqh_skips_h_less_model_reduce2():
  """Under reduce2 no H is added mid-refinement, so flip_nqh skips an H-less
  model: it logs 'skipping', applies no flip, and leaves the model unchanged."""
  from io import StringIO
  saved = reduce_switch.USE_OLD_REDUCE
  try:
    reduce_switch.USE_OLD_REDUCE = False
    m = model_from_str(pdb_str)                  # no hydrogens
    assert not m.has_hd()
    log = StringIO(); m.set_log(log)
    n_before = m.get_number_of_atoms()
    nqh.flip(model=m, log=m.log)                 # skips (no raise)
    assert m.get_number_of_atoms() == n_before
    out = log.getvalue().lower()
    assert "skipping" in out and "hydrogen" in out, log.getvalue()
  finally:
    reduce_switch.USE_OLD_REDUCE = saved
  print("test_flip_nqh_skips_h_less_model_reduce2 OK")

def test_flip_nqh_applies_reduce2_flip():
  """Under reduce2, an H-bearing model with backwards ASN side-chains is flipped
  via the reduce2 decision path, atom-preservingly (no atom added or removed).
  Also exercises the full path get_nqh_flips_reduce2 -> flip_selected, so a
  flip-key format mismatch would surface as 0 flips applied."""
  import os, re, libtbx.load_env
  from io import StringIO
  p = libtbx.env.find_in_repositories(
    relative_path="phenix_regression/mmtbx/ions/3zu8.pdb", test=os.path.isfile)
  if p is None:
    print("3zu8.pdb not found, skipping reduce2 flip-apply test"); return
  saved = reduce_switch.USE_OLD_REDUCE
  try:
    reduce_switch.USE_OLD_REDUCE = False
    dm = DataManager(['model']); dm.process_model_file(p)
    m = dm.get_model(); m.add_crystal_symmetry_if_necessary()
    assert _make_all_asn_backwards(m.get_hierarchy()) > 0
    m.set_sites_cart(m.get_hierarchy().atoms().extract_xyz())
    hm = _h_restrained_model(m)                   # add H + restraints
    assert hm.get_hd_selection().count(True) > 0
    n_before = hm.get_number_of_atoms()
    log = StringIO(); hm.set_log(log)
    nqh.flip(model=hm, log=hm.log)                # reduce2 decision-only flip
    out = log.getvalue()
    assert hm.get_number_of_atoms() == n_before   # atom-preserving
    mobj = re.search(r"Total number of N/Q/H flips:\s*(\d+)", out)
    assert mobj and int(mobj.group(1)) >= 1, out  # a flip was actually applied
  finally:
    reduce_switch.USE_OLD_REDUCE = saved
  print("test_flip_nqh_applies_reduce2_flip OK")

def test_flip_nqh_use_ncs_without_groups_reduce2():
  """use_ncs=True on a model with no NCS groups falls back to a whole-model flip
  (get_master_selection is not consulted) and still flips a backwards ASN, atom-
  preservingly. The NCS master-flip + multiply_ncs propagation itself is covered
  end-to-end by real_space_refine tst_070."""
  import os, re, libtbx.load_env
  from io import StringIO
  p = libtbx.env.find_in_repositories(
    relative_path="phenix_regression/mmtbx/ions/3zu8.pdb", test=os.path.isfile)
  if p is None:
    print("3zu8.pdb not found, skipping use_ncs test"); return
  saved = reduce_switch.USE_OLD_REDUCE
  try:
    reduce_switch.USE_OLD_REDUCE = False
    dm = DataManager(['model']); dm.process_model_file(p)
    m = dm.get_model(); m.add_crystal_symmetry_if_necessary()
    assert _make_all_asn_backwards(m.get_hierarchy()) > 0
    m.set_sites_cart(m.get_hierarchy().atoms().extract_xyz())
    hm = _h_restrained_model(m)
    assert not hm.get_ncs_groups()                 # no NCS -> whole-model fallback
    n_before = hm.get_number_of_atoms()
    log = StringIO(); hm.set_log(log)
    nqh.flip(model=hm, use_ncs=True, log=hm.log)    # safe: falls back to whole model
    assert hm.get_number_of_atoms() == n_before     # atom-preserving
    mo = re.search(r"Total number of N/Q/H flips:\s*(\d+)", log.getvalue())
    assert mo and int(mo.group(1)) >= 1, log.getvalue()
  finally:
    reduce_switch.USE_OLD_REDUCE = saved
  print("test_flip_nqh_use_ncs_without_groups_reduce2 OK")

def test_clash_no_h_reduce2():
  """Under reduce2 (USE_OLD_REDUCE=False), geometry clash() of an H-less model
  is scored on a temporary copy with H added by reduce2: there is a number,
  and the model itself gets no H."""
  saved = reduce_switch.USE_OLD_REDUCE
  try:
    reduce_switch.USE_OLD_REDUCE = False
    model = model_from_str(pdb_str)                    # no hydrogens
    model.process(make_restraints=True)
    n_atoms = model.get_number_of_atoms()
    for use_hydrogens in [True, False]:
      gs = model.geometry_statistics(use_hydrogens=use_hydrogens)
      c = gs.clash()
      assert c.score is not None
      assert c.clashes is not None
      assert gs.mp_score() is not None
      gs.show(log=null_out())
    assert not model.has_hd()
    assert model.get_number_of_atoms() == n_atoms
    # nothing to add H to (statistics without H of a model of H only)
    from scitbx.array_family import flex
    empty = model.get_hierarchy().select(flex.bool(n_atoms, False))
    assert reduce_switch.hierarchy_with_hydrogens(
      pdb_hierarchy    = empty,
      crystal_symmetry = model.crystal_symmetry()).atoms_size() == 0
  finally:
    reduce_switch.USE_OLD_REDUCE = saved
  print("test_clash_no_h_reduce2 OK")

def test_clash_scores_existing_h_reduce2():
  """Under reduce2, an H-bearing model still gets a real (non-None) clashscore:
  Probe runs on the existing H and no reduce is invoked (regression guard for the
  H-present branch of the non-adding observer)."""
  saved = reduce_switch.USE_OLD_REDUCE
  try:
    reduce_switch.USE_OLD_REDUCE = False
    hmodel = reduce_switch.place_and_optimize_hydrogens(
      model=model_from_str(pdb_str), do_flips=False, nuclear=False, log=null_out())
    assert _h_count(hmodel) > 0
    hmodel.process(make_restraints=True)               # engine left no restraints
    gs = hmodel.geometry_statistics(use_hydrogens=True)
    score = gs.clash().score
    assert score is not None and score >= 0, score     # a real clashscore
    assert gs.mp_score() is not None
  finally:
    reduce_switch.USE_OLD_REDUCE = saved
  print("test_clash_scores_existing_h_reduce2 OK")

def test_rsr_per_cycle_clashscore_keeps_h_reduce2():
  """Under reduce2 the real-space per-cycle stats (rsr_model.update_statistics)
  must report a clashscore for an H-bearing model. The bug: geometry_statistics()
  with default use_hydrogens=None strips H (electron table / riding H), so reduce2
  clash() returns None. The fix passes use_hydrogens=True under reduce2."""
  saved = reduce_switch.USE_OLD_REDUCE
  try:
    reduce_switch.USE_OLD_REDUCE = False
    hmodel = reduce_switch.place_and_optimize_hydrogens(
      model=model_from_str(pdb_str), log=null_out())
    hmodel.process(make_restraints=True)
    hmodel.setup_scattering_dictionaries(scattering_table="electron")
    assert hmodel.has_hd()
    xrs = hmodel.get_xray_structure()
    fft_map = xrs.structure_factors(d_min=2.0).f_calc().fft_map(
      resolution_factor=1./3)
    fft_map.apply_sigma_scaling()
    from mmtbx.refinement.real_space import rsr_model
    rm = rsr_model(model=hmodel, map_data=fft_map.real_map_unpadded(), d_min=2.0)
    rm.update_statistics()
    geo = rm.stats_evaluations[-1].geometry
    assert geo is not None and geo.clash.score is not None, \
      "per-cycle clashscore is None (H stripped before clash)"
  finally:
    reduce_switch.USE_OLD_REDUCE = saved
  print("test_rsr_per_cycle_clashscore_keeps_h_reduce2 OK")

def _clash_reduce2(model, **kwds):
  """Under reduce2: clashscore of model.geometry_statistics(**kwds) and the
  number of times H were placed for it. Unless use_hydrogens=True, the other
  statistics must be those of the model without H."""
  saved = reduce_switch.USE_OLD_REDUCE
  orig = reduce_switch.hierarchy_with_hydrogens
  calls = []
  def counted(*args, **kw):
    calls.append(1)
    return orig(*args, **kw)
  try:
    reduce_switch.USE_OLD_REDUCE = False
    reduce_switch.hierarchy_with_hydrogens = counted
    gs = model.geometry_statistics(**kwds)
    assert kwds.get("use_hydrogens") or not gs.model.has_hd(), \
      "statistics model still has H"
    score = gs.clash().score
  finally:
    reduce_switch.hierarchy_with_hydrogens = orig
    reduce_switch.USE_OLD_REDUCE = saved
  return score, len(calls)

def test_clash_stripped_h_scores_own_h_reduce2():
  """Under reduce2, geometry_statistics() of a model with all its H and an
  X-ray table (default use_hydrogens=None removes H for the other statistics)
  gives the clashscore of the model's own H, as use_hydrogens=True does, and
  does not place H again: refinement asks for it for every trial weight. H are
  still placed with an explicit use_hydrogens=False, for a model that lacks an
  H, and if the model cannot be interpreted again (no error then). One H of
  the model is put into a clash, to tell it from a placed one."""
  hmodel = reduce_switch.place_and_optimize_hydrogens(
    model=model_from_str(pdb_str), log=null_out())
  hmodel.process(make_restraints=True)
  sites_cart = hmodel.get_sites_cart()
  i_h = hmodel.selection("resname ALA and name HA").iselection()[0]
  i_o = hmodel.selection("resname GLY and name O").iselection()[0]
  x, y, z = sites_cart[i_o]
  sites_cart[i_h] = (x, y+1.5, z)
  hmodel.set_sites_cart(sites_cart)
  own = _clash_reduce2(hmodel, use_hydrogens=True)[0]
  score, n = _clash_reduce2(hmodel)
  assert n == 0, "H placed again %d time(s)" % n
  assert abs(score - own) < 1.e-6, (score, own)
  placed, n = _clash_reduce2(hmodel, use_hydrogens=False)
  assert n == 1 and abs(placed - own) > 1, (n, placed, own)
  partial = hmodel.select(~hmodel.selection("resname SER and name HA"))
  score, n = _clash_reduce2(partial)
  assert n == 1 and abs(score - placed) < 1.e-6, (n, score, placed)
  def cannot_interpret():
    raise Sorry("model cannot be interpreted")
  hmodel.has_all_hydrogens = cannot_interpret
  score, n = _clash_reduce2(hmodel)
  assert n == 1 and abs(score - placed) < 1.e-6, (n, score, placed)
  print("test_clash_stripped_h_scores_own_h_reduce2 OK")

def test_clash_h_bond_lengths_and_table_reduce2():
  """Under reduce2 the model's own H are scored only if their bond lengths are
  those of the scattering table: neutron lengths with the neutron table (riding
  H). With neutron lengths and an X-ray table, or X-ray lengths and the neutron
  table, H are placed, as before."""
  hmodel = reduce_switch.place_and_optimize_hydrogens(
    model=model_from_str(pdb_str), nuclear=True, log=null_out())
  hmodel.process(make_restraints=True)
  neutron_lengths = hmodel.has_hd_at_neutron_distances()
  assert neutron_lengths is True, neutron_lengths
  n = _clash_reduce2(hmodel)[1]
  assert n == 1, "neutron lengths, X-ray table: H placed %d time(s)" % n
  params = hmodel.get_default_pdb_interpretation_params()
  params.pdb_interpretation.use_neutron_distances = True
  hmodel.process(pdb_interpretation_params=params, make_restraints=True)
  hmodel.setup_scattering_dictionaries(scattering_table="neutron")
  hmodel.setup_riding_h_manager()
  neutron_lengths = hmodel.has_hd_at_neutron_distances()
  assert neutron_lengths is True, neutron_lengths
  n = _clash_reduce2(hmodel)[1]
  assert n == 0, "neutron lengths, neutron table: H placed %d time(s)" % n
  hmodel = reduce_switch.place_and_optimize_hydrogens(
    model=model_from_str(pdb_str), log=null_out())
  hmodel.process(make_restraints=True)
  hmodel.setup_scattering_dictionaries(scattering_table="neutron")
  hmodel.setup_riding_h_manager()
  neutron_lengths = hmodel.has_hd_at_neutron_distances()
  assert neutron_lengths is False, neutron_lengths
  n = _clash_reduce2(hmodel)[1]
  assert n == 1, "X-ray lengths, neutron table: H placed %d time(s)" % n
  print("test_clash_h_bond_lengths_and_table_reduce2 OK")

def test_molprobity_validation_adds_h_reduce2():
  """Standalone comprehensive validation (mmtbx.validation.molprobity.molprobity)
  needs a real clashscore. Under reduce2 clash() is a non-adding observer, so for
  an H-less model clash.clashes is None (-> AttributeError on
  probe_clashscore_manager). Per policy, molprobity adds H itself -- gated on
  use_old_reduce(), on a copy -- so clash() then scores the (added) H. No-op under
  reduce1."""
  import mmtbx.validation.molprobity
  saved = reduce_switch.USE_OLD_REDUCE
  try:
    reduce_switch.USE_OLD_REDUCE = False
    m = model_from_str(pdb_str)                       # no hydrogens
    assert not m.has_hd()
    v = mmtbx.validation.molprobity.molprobity(model=m, keep_hydrogens=False)
    assert v.clashes is not None                      # H added -> real clash object
    assert v.clashscore() is not None                 # a real clashscore, not None
  finally:
    reduce_switch.USE_OLD_REDUCE = saved
  print("test_molprobity_validation_adds_h_reduce2 OK")

def test_reduce2_flips_applies_wholesale():
  """USE_REDUCE2_FLIPS on: flip() applies reduce2's flips AND optimized H wholesale
  via the Optimizer (one run), atom-preserving even though reduce2 would otherwise
  delete H (3zu8 has a His near Ni). A flip is actually performed and H are kept."""
  import os, re, libtbx.load_env
  from io import StringIO
  from mmtbx.reduce import Optimizers
  p = libtbx.env.find_in_repositories(
    relative_path="phenix_regression/mmtbx/ions/3zu8.pdb", test=os.path.isfile)
  if p is None:
    print("3zu8.pdb not found, skipping wholesale flip test"); return
  saved_old   = reduce_switch.USE_OLD_REDUCE
  saved_flips = getattr(reduce_switch, "USE_REDUCE2_FLIPS", False)
  try:
    reduce_switch.USE_OLD_REDUCE = False
    dm = DataManager(['model']); dm.process_model_file(p)
    m = dm.get_model(); m.add_crystal_symmetry_if_necessary()
    assert _make_all_asn_backwards(m.get_hierarchy()) > 0
    m.set_sites_cart(m.get_hierarchy().atoms().extract_xyz())
    hm = _h_restrained_model(m)
    n_before = hm.get_number_of_atoms()
    hsel = hm.get_hd_selection()
    # reduce2 WOULD delete H here and wants flips -> atom-preservation is non-trivial
    chk = hm.deep_copy()
    opt = Optimizers.Optimizer(reduce_switch.default_probe_phil(), True, chk,
                               modelIndex=None, altID="")
    assert len(opt.getHydrogensToDelete()) > 0           # reduce2 wants to delete H
    assert len(opt.getFlippedAmides()) + len(opt.getFlippedHistidines()) >= 1
    # switch 1 ON: wholesale flips + H, atom-preserving (deletions NOT applied)
    reduce_switch.USE_REDUCE2_FLIPS = True
    sites_before = hm.get_sites_cart().deep_copy()
    log = StringIO()
    nqh.flip(model=hm, log=log)
    assert hm.get_number_of_atoms() == n_before          # atom-preserving
    assert hm.has_hd()
    mo = re.search(r"Total number of N/Q/H flips:\s*(\d+)", log.getvalue())
    assert mo and int(mo.group(1)) >= 1, log.getvalue()  # a flip was applied
    moved = (hm.get_sites_cart() - sites_before).norms() > 0.1
    assert (moved & ~hsel).count(True) > 0               # heavy atoms flipped
  finally:
    reduce_switch.USE_OLD_REDUCE   = saved_old
    reduce_switch.USE_REDUCE2_FLIPS = saved_flips
  print("test_reduce2_flips_applies_wholesale OK")

# His36 of 1a6m (heavy atoms only).
_his_atoms = [
  ("N",   (18.824, 16.000, -3.674)), ("CA",  (17.931, 16.835, -4.470)),
  ("C",   (18.616, 18.103, -4.877)), ("O",   (18.445, 19.170, -4.297)),
  ("CB",  (16.629, 17.148, -3.681)), ("CG",  (15.962, 15.936, -3.173)),
  ("ND1", (15.130, 15.122, -3.916)), ("CD2", (16.038, 15.336, -1.936)),
  ("CE1", (14.734, 14.111, -3.162)), ("NE2", (15.270, 14.220, -1.964))]

def _his_fragment_str():
  """Four isolated His (chains A-D, 25 A apart), each with SO4 acceptor O 2.9 A
  out from the listed ring atoms. A: ND1, B: NE2, C: ND1+NE2, D: CD2+CE1 (only a
  ring flip gives those two N-H partners)."""
  import math
  from scitbx import matrix
  targets = [("ND1",), ("NE2",), ("ND1", "NE2"), ("CD2", "CE1")]
  xyz = dict((n, matrix.col(x)) for n, x in _his_atoms)
  cen = sum([xyz[n] for n in ("CG", "ND1", "CD2", "CE1", "NE2")],
            matrix.col((0, 0, 0))) / 5
  c, s = math.cos(math.radians(109.47)), math.sin(math.radians(109.47))
  fmt = "%-6s%5d  %-3s %3s %s%4d    %8.3f%8.3f%8.3f  1.00 10.00          %2s"
  lines = ["CRYST1  100.000  100.000  100.000  90.00  90.00  90.00 P 1"]
  i_seq = 1
  for i, chain in enumerate("ABCD"):
    shift = matrix.col((25.0 * i, 0, 0))
    for n, x in _his_atoms:
      p = matrix.col(x) + shift
      lines.append(fmt % ("ATOM", i_seq, n, "HIS", chain, 1, p[0], p[1], p[2], n[0]))
      i_seq += 1
    for j, t in enumerate(targets[i]):
      u = (xyz[t] - cen).normalize()
      o1 = xyz[t] + 2.9 * u + shift
      sp = o1 + 1.47 * u
      p1 = u.ortho().normalize(); p2 = u.cross(p1)
      atoms = [("S", sp), ("O1", o1)] + [
        ("O%d" % (k + 2), sp + 1.47 * (-u * c + (p1 * math.cos(a) + p2 * math.sin(a)) * s))
        for k, a in enumerate((0, 2 * math.pi / 3, 4 * math.pi / 3))]
      for n, p in atoms:
        lines.append(fmt % ("HETATM", i_seq, n, "SO4", chain, 101 + j,
                            p[0], p[1], p[2], n[0]))
        i_seq += 1
  return "\n".join(lines + ["END"]) + "\n"

def _ring_h_and_heavy_shift(model, ref_model):
  """({chain: 'HD1'|'HE2'|'HD1+HE2'|''}, max heavy-atom shift vs ref_model)."""
  def key(a):
    return (a.chain().id, a.parent().resname, a.parent().parent().resseq, a.name)
  ref = dict((key(a), a.xyz) for a in ref_model.get_hierarchy().atoms())
  ring_h = {}
  shift = 0.0
  for a in model.get_hierarchy().atoms():
    if a.element_is_hydrogen():
      if a.name.strip() in ("HD1", "HE2"):
        ring_h.setdefault(a.chain().id, []).append(a.name.strip())
      continue
    d = sum((x - y) ** 2 for x, y in zip(a.xyz, ref[key(a)])) ** 0.5
    shift = max(shift, d)
  return dict((k, "+".join(sorted(v))) for k, v in ring_h.items()), shift

def test_his_protonation_without_flips():
  """optimize_his_protonation=True with do_flips=False: reduce2 picks each His
  ring protonation (both tautomers and HD1+HE2 reachable) and moves no heavy atom,
  even where a ring flip scores better. Default keeps H on both ring N."""
  s = _his_fragment_str()
  default = reduce_switch.place_and_optimize_hydrogens(
    model=model_from_str(s), do_flips=False, log=null_out())
  ring_h, shift = _ring_h_and_heavy_shift(default, model_from_str(s))
  assert ring_h == {"A": "HD1+HE2", "B": "HD1+HE2", "C": "HD1+HE2",
                    "D": "HD1+HE2"}, ring_h
  assert shift < 1.e-3, shift
  flipped = reduce_switch.place_and_optimize_hydrogens(
    model=model_from_str(s), do_flips=True, log=null_out())
  ring_h, shift = _ring_h_and_heavy_shift(flipped, model_from_str(s))
  assert shift > 1.0, shift                        # the fragment favours a flip of D
  his = reduce_switch.place_and_optimize_hydrogens(
    model=model_from_str(s), do_flips=False, optimize_his_protonation=True,
    log=null_out())
  ring_h, shift = _ring_h_and_heavy_shift(his, model_from_str(s))
  assert ring_h == {"A": "HD1", "B": "HE2", "C": "HD1+HE2", "D": "HD1"}, ring_h
  assert shift < 1.e-3, shift                      # no ring or amide flipped
  print("test_his_protonation_without_flips OK")

def _report():
  return group_args(flips=[], metal_amines_nh2=[], symmetry_copies=[])

def _hg_to_asp(model):
  from mmtbx.regression.tst_reduce2_symmetry_copies import hg_to_asp
  return hg_to_asp(model.model_as_pdb())

def test_symmetry_copies_option():
  """crystal_symmetry: the Optimizer sees the symmetry copies. Ser A 1 OG is
  2.65 A from a carboxylate O of the Asp B 1 mate (P 1 2 1): its HG turns to
  that O with copies and not without (None, the default; or the CRYST1 1 1 1
  placeholder). One report line per model, also in the multi-model path."""
  from mmtbx.regression import tst_reduce2_symmetry_copies as tsc
  ser_asp_str = tsc.ser_asp_str
  default = reduce_switch.place_and_optimize_hydrogens(
    model=model_from_str(ser_asp_str), log=null_out())
  assert _hg_to_asp(default) > 2.5, _hg_to_asp(default)
  m = model_from_str(ser_asp_str)
  report = _report()
  on = reduce_switch.place_and_optimize_hydrogens(model=m, log=null_out(),
    crystal_symmetry=m.crystal_symmetry(), report=report)
  assert _hg_to_asp(on) < 2.0, _hg_to_asp(on)
  assert len(report.symmetry_copies) == 1, report.symmetry_copies
  assert report.symmetry_copies[0].startswith(
    "Symmetry copies (fixed environment): model 1, 29 copy atoms"), \
    report.symmetry_copies
  # the placeholder cell: no copies, said so
  atoms = "".join(l + "\n" for l in ser_asp_str.splitlines()
    if l.startswith("ATOM"))
  text = tsc.cryst1_placeholder + atoms + "END\n"
  # the input's own symmetry: model_from_str() boxes this model
  import iotbx.pdb
  cs = iotbx.pdb.input(source_info=None, lines=text).crystal_symmetry()
  report = _report()
  reduce_switch.place_and_optimize_hydrogens(model=model_from_str(text),
    log=null_out(), crystal_symmetry=cs, report=report)
  assert report.symmetry_copies == [
    "none: no unit cell, or the CRYST1 1 1 1 placeholder"], report
  # two models: copies per model
  lines = ser_asp_str.splitlines()
  body = [l for l in lines if l.startswith("ATOM")]
  two = "\n".join([lines[0], "MODEL        1"] + body + ["ENDMDL",
    "MODEL        2"] + body + ["ENDMDL", "END"]) + "\n"
  m = model_from_str(two)
  report = _report()
  on = reduce_switch.place_and_optimize_hydrogens(model=m, log=null_out(),
    crystal_symmetry=m.crystal_symmetry(), report=report)
  # each MODEL is named by its id, not the Optimizer's own count
  assert len(report.symmetry_copies) == 2, report.symmetry_copies
  for i, line in enumerate(report.symmetry_copies):
    assert line.startswith("Symmetry copies (fixed environment): model %d, "
      "29 copy atoms" % (i + 1)), report.symmetry_copies
  for i in (0, 1):
    assert tsc.hg_to_asp(on.model_as_pdb(), i) < 2.0, i
  print("test_symmetry_copies_option OK")

def test_metal_amine_option():
  """metal_bound_amines_as_nh2: 1xmk Lys A 359 NZ on Cd A 396 (2.21 A) gets
  two H instead of three, and is reported."""
  from mmtbx.regression.reduce2_metal_amine_utils import pdb_lys_cd
  def nz_h(model):
    return sorted(a.name.strip() for a in model.get_hierarchy().atoms()
      if a.name.strip().startswith("HZ"))
  default = reduce_switch.place_and_optimize_hydrogens(
    model=model_from_str(pdb_lys_cd), log=null_out())
  assert nz_h(default) == ["HZ1", "HZ2", "HZ3"], nz_h(default)
  report = _report()
  nh2 = reduce_switch.place_and_optimize_hydrogens(
    model=model_from_str(pdb_lys_cd), log=null_out(),
    metal_bound_amines_as_nh2=True, report=report)
  assert len(nz_h(nh2)) == 2, nz_h(nh2)
  assert len(report.metal_amines_nh2) == 1, report.metal_amines_nh2
  text, contact = report.metal_amines_nh2[0]
  assert text.startswith("NZ  LYS A 359: "), text
  assert "CD    CD A 396" in contact, contact
  print("test_metal_amine_option OK")

def test_new_options_default_off():
  """The two new arguments default to off, and a report changes nothing:
  the same model as without them. The report lists flips (do_flips)."""
  from mmtbx.regression.reduce2_metal_amine_utils import pdb_lys_cd
  from mmtbx.regression.tst_reduce2_symmetry_copies import ser_asp_str
  for s in (pdb_lys_cd, ser_asp_str, _his_fragment_str()):
    plain = reduce_switch.place_and_optimize_hydrogens(
      model=model_from_str(s), do_flips=True, log=null_out())
    report = _report()
    explicit = reduce_switch.place_and_optimize_hydrogens(
      model=model_from_str(s), do_flips=True, log=null_out(),
      metal_bound_amines_as_nh2=False, crystal_symmetry=None, report=report)
    assert plain.model_as_pdb() == explicit.model_as_pdb()
    assert report.metal_amines_nh2 == [], report
    assert report.symmetry_copies == ["not requested"], report
  # the His fragment favours a ring flip of His D (test above)
  assert [f for f in report.flips if f[1] == "D" and f[6] == "His"], \
    report.flips
  print("test_new_options_default_off OK")

def his_d_str(mode):
  """His D of _his_fragment_str() and its SO4 (a ring flip gives both N-H an
  acceptor). mode 'blank': as it is; 'so4_split': the SO4 as conformer B at
  its site and conformer A 30 A away (passes B then A: the last decides the
  blank His); 'his_split': the His as conformers A and B, the SO4 blank."""
  out = []
  for l in _his_fragment_str().splitlines():
    if l.startswith(("ATOM", "HETATM")) and l[21] != "D": continue
    if not l.startswith(("ATOM", "HETATM")):
      out.append(l); continue
    het = l.startswith("HETATM")
    if (mode == "so4_split" and het) or (mode == "his_split" and not het):
      a = l[:16] + "A" + l[17:54] + "  0.50" + l[60:]
      if het:
        a = a[:30] + "%8.3f" % (float(l[30:38]) + 30.0) + a[38:]
      out += [a, l[:16] + "B" + l[17:54] + "  0.50" + l[60:]]
    else:
      out.append(l)
  return "\n".join(out) + "\n"

def his_zn_str():
  """One His with a Zn 2.1 A out from CD2: only the flipped ring puts an N
  on the Zn (the Optimizer's ion lock-down); an ethanol 4 A out from CE1."""
  from scitbx import matrix
  xyz = dict((n, matrix.col(x)) for n, x in _his_atoms)
  cen = sum([xyz[n] for n in ("CG", "ND1", "CD2", "CE1", "NE2")],
    matrix.col((0, 0, 0))) / 5
  zn = xyz["CD2"] + 2.1 * (xyz["CD2"] - cen).normalize()
  fmt = "%-6s%5d  %-3s %3s %s%4d    %8.3f%8.3f%8.3f  1.00 10.00          %2s"
  lines = ["CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1"]
  for i, (n, x) in enumerate(_his_atoms):
    lines.append(fmt % ("ATOM", i + 1, n, "HIS", "A", 1, x[0], x[1], x[2],
      n[0]))
  lines.append(fmt % ("HETATM", 20, "ZN", " ZN", "A", 101, zn[0], zn[1], zn[2],
    "ZN"))
  e = xyz["CE1"] + 4.0 * (xyz["CE1"] - cen).normalize()
  for k, (n, d) in enumerate((("C1", (0, 0, 0)), ("C2", (1.5, 0, 0)),
      ("O", (-0.5, 1.3, 0)))):
    p = e + matrix.col(d)
    lines.append(fmt % ("HETATM", 21 + k, n, "EOH", "A", 201, p[0], p[1], p[2],
      n[0]))
  return "\n".join(lines + ["END"]) + "\n"

def his_cu_box_str():
  """7T5E His A 1 on Cu A 301 with its glycan, the Cu moved by one edge of a
  P 1 box (CRYST1): the Cu binds the amine only across that box."""
  import iotbx.pdb
  from mmtbx.regression.reduce2_metal_amine_utils import pdb_his_cu_glycan
  h = iotbx.pdb.input(lines=pdb_his_cu_glycan, source_info=None
    ).construct_hierarchy()
  xs = [a.xyz[0] for a in h.atoms()]
  edge = max(xs) - min(xs) + 12.0
  for a in h.atoms():
    if a.parent().resname.strip() == "CU":
      a.xyz = (a.xyz[0] + edge, a.xyz[1], a.xyz[2])
  from cctbx import crystal
  cs = crystal.symmetry((edge, edge, edge, 90, 90, 90), "P 1")
  return h.as_pdb_string(crystal_symmetry=cs)

def test_flips_from_final_model():
  """report.flips are the residues whose final heavy atoms are flipped: a
  blank His flipped only in the first conformer pass is not listed; each
  flipped conformer once; with do_flips=False nothing, except a His whose Zn
  binds only the flipped ring when optimize_his_protonation is False."""
  def flips(s, **kw):
    report = _report()
    reduce_switch.place_and_optimize_hydrogens(model=model_from_str(s),
      log=null_out(), report=report, **kw)
    return report.flips
  key = ("", "D", "   1", " ", "HIS")
  assert flips(his_d_str("blank"), do_flips=True) == [key + ("", "His")]
  assert flips(his_d_str("so4_split"), do_flips=True) == []
  assert flips(his_d_str("his_split"), do_flips=True) == [
    key + ("A", "His"), key + ("B", "His")]
  his = [("", "A", "   1", " ", "HIS", "", "His")]
  assert flips(his_zn_str(), do_flips=True, optimize_his_protonation=True) \
    == his
  assert flips(his_zn_str(), do_flips=False) == his
  assert flips(his_zn_str(), do_flips=False,
    optimize_his_protonation=True) == []
  print("test_flips_from_final_model OK")

def test_ion_lock_without_flips():
  """His A 1 of his_zn_str(), whose Zn binds only the flipped ring, without
  do_flips: the ion lock-down flips it (a ring N on the Zn, without its H)
  unless optimize_his_protonation, which moves no heavy atom (the ring CD2
  and its H stay on the Zn side)."""
  from scitbx import matrix
  def near_zn(**kw):
    m = reduce_switch.place_and_optimize_hydrogens(
      model=model_from_str(his_zn_str()), log=null_out(), do_flips=False, **kw)
    atoms = dict((a.name.strip(), a) for a in m.get_hierarchy().atoms()
      if a.parent().resname.strip() in ("HIS", "ZN"))
    zn = matrix.col(atoms["ZN"].xyz)
    return dict((n, (matrix.col(atoms[n].xyz) - zn).length())
      for n in ("ND1", "CD2", "NE2", "CE1", "HD1", "HD2", "HE2") if n in atoms)
  d = near_zn()
  assert d["ND1"] < 2.3 and "HD1" not in d, d
  def key(a):
    return (a.parent().resname, a.name.strip())
  start = dict((key(a), a.xyz) for a in
    model_from_str(his_zn_str()).get_hierarchy().atoms())
  m = reduce_switch.place_and_optimize_hydrogens(
    model=model_from_str(his_zn_str()), log=null_out(), do_flips=False,
    optimize_his_protonation=True)
  for a in m.get_hierarchy().atoms():
    if a.element.strip() != "H":
      # round-off only (1e-15 A)
      d = (matrix.col(a.xyz) - matrix.col(start[key(a)])).length()
      assert d < 1e-6, (key(a), d)
  d = near_zn(optimize_his_protonation=True)
  assert abs(d["CD2"] - 2.1) < 0.01 and d["HD2"] < 1.3, d
  print("test_ion_lock_without_flips OK")

def test_hierarchy_with_hydrogens_his():
  """hierarchy_with_hydrogens() (the copy that clashscore and the model
  statistics score), flips off: each His ring keeps its input orientation
  and its protonation is chosen, also for a His whose Zn binds only the
  flipped ring."""
  def run(s):
    m = model_from_str(s)
    h = reduce_switch.hierarchy_with_hydrogens(
      pdb_hierarchy    = m.get_hierarchy(),
      crystal_symmetry = m.crystal_symmetry())
    assert not m.has_hd()                            # the input gets no H
    return _ring_h_and_heavy_shift(group_args(get_hierarchy=lambda: h),
      model_from_str(s))
  ring_h, shift = run(_his_fragment_str())
  assert ring_h == {"A": "HD1", "B": "HE2", "C": "HD1+HE2", "D": "HD1"}, ring_h
  assert shift < 1.e-3, shift
  ring_h, shift = run(his_zn_str())
  assert shift < 1.e-3, shift                        # no ion lock-down flip
  print("test_hierarchy_with_hydrogens_his OK")

def his_water_str():
  """_his_fragment_str() with a water 2.0 A out from NE2 of His D: too close
  for an H on that N."""
  from scitbx import matrix
  xyz = dict((n, matrix.col(x)) for n, x in _his_atoms)
  cen = sum([xyz[n] for n in ("CG", "ND1", "CD2", "CE1", "NE2")],
    matrix.col((0, 0, 0))) / 5
  p = xyz["NE2"] + 2.0 * (xyz["NE2"] - cen).normalize() + matrix.col((75, 0, 0))
  water = "HETATM  900  O   HOH D 201    %8.3f%8.3f%8.3f  1.00 10.00           O"
  return _his_fragment_str().replace("END\n", water % tuple(p) + "\nEND\n")

def test_add_hydrogens_his():
  """add_hydrogens(old=False) without flips (the final statistics of
  real-space refinement): the protonation of each His is chosen and no heavy
  atom moves, as in hierarchy_with_hydrogens()."""
  s = _his_fragment_str()
  m = reduce_switch.add_hydrogens(model=model_from_str(s), old=False,
    log=null_out())
  ring_h, shift = _ring_h_and_heavy_shift(m, model_from_str(s))
  assert ring_h == {"A": "HD1", "B": "HE2", "C": "HD1+HE2", "D": "HD1"}, ring_h
  assert shift < 1.e-3, shift
  print("test_add_hydrogens_his OK")

def test_add_hydrogens_keeps_supplied_his_h():
  """add_hydrogens(old=False, keep_existing_H=True): a supplied His ring H
  stays. Only HE2 of His A is supplied; the choice of the protonation would
  take it away (HD1 alone, see test_add_hydrogens_his)."""
  from scitbx import matrix
  xyz = dict((n, matrix.col(x)) for n, x in _his_atoms)
  cen = sum([xyz[n] for n in ("CG", "ND1", "CD2", "CE1", "NE2")],
    matrix.col((0, 0, 0))) / 5
  p = xyz["NE2"] + 0.86 * (xyz["NE2"] - cen).normalize()
  he2 = "ATOM    900  HE2 HIS A   1    %8.3f%8.3f%8.3f  1.00 10.00           H"
  lines = _his_fragment_str().splitlines()
  i = [k for k, l in enumerate(lines) if l[12:21] == " NE2 HIS "
    and l[21] == "A"]
  assert len(i) == 1, i
  lines.insert(i[0] + 1, he2 % tuple(p))
  s = "\n".join(lines) + "\n"
  def ring_h(model):
    out = set()
    for a in model.get_hierarchy().atoms():
      ag = a.parent()
      if ag.resname == "HIS" and a.name.strip() in ("HD1", "HE2"):
        rg = ag.parent()
        out.add((rg.parent().id, rg.resseq.strip(), ag.altloc,
          a.name.strip()))
    return out
  supplied = ring_h(model_from_str(s))
  assert supplied == set([("A", "1", "", "HE2")]), supplied
  m = reduce_switch.add_hydrogens(model=model_from_str(s), old=False,
    keep_existing_H=True, log=null_out())
  assert supplied.issubset(ring_h(m)), sorted(ring_h(m))
  print("test_add_hydrogens_keeps_supplied_his_h OK")

def test_metal_contact_symmetry():
  """input_crystal_symmetry: placement's metal contacts across the model's
  own symmetry by default ('from_model', as before), none with None (a map
  box). The amine of His A 1 binds the Cu only across the P 1 box."""
  def nh2(**kw):
    report = _report()
    reduce_switch.place_and_optimize_hydrogens(
      model=model_from_str(his_cu_box_str()), log=null_out(), report=report,
      metal_bound_amines_as_nh2=True, raise_on_missing=False, **kw)
    return report.metal_amines_nh2
  across = nh2()
  assert len(across) == 1 and across[0][0].startswith("N   HIS A   1: "), \
    across
  assert " sym x-1,y,z" in across[0][1], across
  assert nh2(input_crystal_symmetry=None) == []
  print("test_metal_contact_symmetry OK")

def input_names_str():
  """Cut from 5cvr with the names as deposited, which are not IUPAC in Arg
  189, Glu 190 and Phe 191. OE2 of Glu 190 is 2.28 A from OG1 of Thr 232.
  The water is added, 2.2 A from OE1 of Glu 190."""
  return """\
CRYST1   75.270   75.270  212.430  90.00  90.00  90.00 I 4 2 2
ATOM   1123  N   ARG A 189       4.517  11.422 -33.058  1.00 93.80           N
ATOM   1124  CA  ARG A 189       4.441  11.044 -34.456  1.00 86.94           C
ATOM   1125  C   ARG A 189       3.038  10.789 -34.974  1.00 84.04           C
ATOM   1126  O   ARG A 189       2.816  10.998 -36.160  1.00 78.71           O
ATOM   1127  CB  ARG A 189       5.329   9.834 -34.735  1.00 82.97           C
ATOM   1128  CG  ARG A 189       4.802   8.497 -34.386  1.00 89.42           C
ATOM   1129  CD  ARG A 189       5.841   7.449 -34.816  1.00 91.85           C
ATOM   1130  NE  ARG A 189       5.980   7.364 -36.272  1.00 88.44           N
ATOM   1131  CZ  ARG A 189       6.154   6.222 -36.933  1.00 82.46           C
ATOM   1132  NH1 ARG A 189       6.254   6.211 -38.262  1.00 68.60           N
ATOM   1133  NH2 ARG A 189       6.211   5.085 -36.256  1.00 84.68           N
ATOM   1134  N   GLU A 190       2.088  10.372 -34.138  1.00 80.85           N
ATOM   1135  CA  GLU A 190       0.710  10.311 -34.646  1.00 84.98           C
ATOM   1136  C   GLU A 190      -0.289  11.236 -33.927  1.00 79.81           C
ATOM   1137  O   GLU A 190      -0.453  11.184 -32.711  1.00 79.13           O
ATOM   1138  CB  GLU A 190       0.184   8.886 -34.602  1.00 96.62           C
ATOM   1139  CG  GLU A 190      -1.235   8.734 -35.177  1.00103.51           C
ATOM   1140  CD  GLU A 190      -1.323   7.610 -36.193  1.00111.09           C
ATOM   1141  OE1 GLU A 190      -2.439   7.119 -36.463  1.00115.04           O
ATOM   1142  OE2 GLU A 190      -0.259   7.224 -36.731  1.00108.75           O
ATOM   1143  N   PHE A 191      -0.971  12.079 -34.687  1.00 80.71           N
ATOM   1144  CA  PHE A 191      -2.005  12.904 -34.092  1.00 75.94           C
ATOM   1145  C   PHE A 191      -3.158  13.139 -35.063  1.00 72.97           C
ATOM   1146  O   PHE A 191      -3.017  12.962 -36.258  1.00 70.04           O
ATOM   1147  CB  PHE A 191      -1.406  14.232 -33.615  1.00 76.77           C
ATOM   1148  CG  PHE A 191      -0.709  15.022 -34.700  1.00 72.45           C
ATOM   1149  CD1 PHE A 191       0.653  14.889 -34.914  1.00 71.17           C
ATOM   1150  CD2 PHE A 191      -1.420  15.900 -35.500  1.00 68.57           C
ATOM   1151  CE1 PHE A 191       1.294  15.626 -35.913  1.00 65.32           C
ATOM   1152  CE2 PHE A 191      -0.804  16.619 -36.488  1.00 62.50           C
ATOM   1153  CZ  PHE A 191       0.553  16.486 -36.698  1.00 64.20           C
ATOM   1461  N   ILE A 231      -2.570  12.191 -38.870  1.00 64.95           N
ATOM   1462  CA  ILE A 231      -1.275  12.533 -39.428  1.00 64.49           C
ATOM   1463  C   ILE A 231      -0.228  11.731 -38.707  1.00 65.31           C
ATOM   1464  O   ILE A 231      -0.227  11.637 -37.480  1.00 65.79           O
ATOM   1465  CB  ILE A 231      -0.948  14.053 -39.302  1.00 62.78           C
ATOM   1466  CG1 ILE A 231      -1.982  14.902 -40.062  1.00 58.91           C
ATOM   1467  CG2 ILE A 231       0.451  14.352 -39.838  1.00 59.83           C
ATOM   1468  CD1 ILE A 231      -1.893  14.822 -41.608  1.00 58.98           C
ATOM   1469  N   THR A 232       0.652  11.120 -39.472  1.00 62.55           N
ATOM   1470  CA  THR A 232       1.746  10.400 -38.861  1.00 71.42           C
ATOM   1471  C   THR A 232       3.009  11.058 -39.325  1.00 65.74           C
ATOM   1472  O   THR A 232       3.211  11.204 -40.529  1.00 63.56           O
ATOM   1473  CB  THR A 232       1.738   8.896 -39.222  1.00 80.34           C
ATOM   1474  OG1 THR A 232       0.637   8.264 -38.554  1.00 84.14           O
ATOM   1475  CG2 THR A 232       3.037   8.223 -38.786  1.00 80.15           C
ATOM   1476  N   ILE A 233       3.846  11.489 -38.386  1.00 65.97           N
ATOM   1477  CA  ILE A 233       5.130  12.050 -38.776  1.00 70.92           C
ATOM   1478  C   ILE A 233       6.206  10.976 -38.836  1.00 73.99           C
ATOM   1479  O   ILE A 233       6.509  10.318 -37.848  1.00 81.01           O
ATOM   1480  CB  ILE A 233       5.567  13.172 -37.838  1.00 71.58           C
ATOM   1481  CG1 ILE A 233       4.453  14.205 -37.745  1.00 68.21           C
ATOM   1482  CG2 ILE A 233       6.820  13.832 -38.389  1.00 69.58           C
ATOM   1483  CD1 ILE A 233       4.777  15.380 -36.887  1.00 68.24           C
HETATM 9001  O   HOH A 401      -4.405   6.254 -36.939  1.00 40.00           O
END
"""

INPUT_NAMES_H = ((189, "HH11", "NH1"), (189, "HH12", "NH1"),
  (189, "HH21", "NH2"), (189, "HH22", "NH2"), (191, "HD1", "CD1"),
  (191, "HD2", "CD2"), (191, "HE1", "CE1"), (191, "HE2", "CE2"))
INPUT_NAMES_PAIRS = {189: ("NH1", "NH2"), 191: ("CD1", "CD2", "CE1", "CE2")}

def input_names_h_parents(model, nuclear=False, residues=(189, 191)):
  """{(resseq, altloc, element, name): [(name of the bonded atom, bond
  length)]} of the H and D of residues (None: all), from the restraints of
  the model. Made here if it has none, as probe2 makes them: the default
  processing would exchange the names under test."""
  if model.get_restraints_manager() is None:
    from mmtbx.programs import probe2
    model.process(make_restraints=True,
      pdb_interpretation_params=probe2.getPdbInterpretationParams(nuclear))
  atoms = model.get_atoms()
  bonded = model.get_restraints_manager().geometry.shell_sym_tables[
    0].full_simple_connectivity()
  result = {}
  for h in atoms:
    resseq = h.parent().parent().resseq_as_int()
    if not h.element_is_hydrogen(): continue
    if residues is not None and resseq not in residues: continue
    for i in bonded[h.i_seq]:
      result.setdefault((resseq, h.parent().altloc, h.element.strip(),
        h.name.strip()), []).append(
        (atoms[i].name.strip(), h.distance(atoms[i])))
  return result

def check_input_names(model, input_str, expected, nuclear=False,
    residues=(189, 191)):
  """The heavy atoms of the model are those of input_str (by residue,
  altloc and name), none off its site, and each of expected, (resseq,
  altloc, element, name, parent name), is there once, bonded to that parent
  and on it; no other H or D of the residue has the name of one of them."""
  def key(a):
    return (a.parent().parent().resseq_as_int(), a.parent().altloc, a.name)
  def heavy(m):
    return [a for a in m.get_hierarchy().atoms()
      if not a.element_is_hydrogen()]
  input_atoms = heavy(model_from_str(input_str))
  counts = Counter(key(a) for a in heavy(model))
  counts.subtract(Counter(key(a) for a in input_atoms))
  differ = sorted((k, n) for k, n in counts.items() if n != 0)
  assert not differ, differ
  sites = dict((key(a), a.xyz) for a in input_atoms)
  for a in heavy(model):
    assert max(abs(x - y) for x, y in zip(a.xyz, sites[key(a)])) < 1.e-3, \
      key(a)
  parents = input_names_h_parents(model, nuclear, residues)
  for resseq, altloc, element, name, parent in expected:
    found = parents.get((resseq, altloc, element, name))
    assert found is not None and len(found) == 1, (
      resseq, altloc, element, name, found, sorted(parents))
    assert found[0][0] == parent and found[0][1] < 1.3, (
      resseq, altloc, name, found)
  names = set((e[0], e[3][1:]) for e in expected)
  listed = set(e[:4] for e in expected)
  extra = [k for k in parents if (k[0], k[3][1:]) in names
    and k not in listed]
  assert not extra, extra

def with_altlocs(names, altlocs):
  """INPUT_NAMES_H in each of altlocs, as (resseq, altloc, element, name,
  parent name)"""
  return [(resseq, altloc, name[0], name, parent)
    for resseq, name, parent in INPUT_NAMES_H if name in names
    for altloc in altlocs]

ALL_INPUT_NAMES = [name for _, name, _ in INPUT_NAMES_H]

def test_input_atom_names_kept():
  """The helpers that add H for validation leave the names of symmetric
  atoms as in the input (no exchange to IUPAC): every heavy atom keeps its
  site, and the H are named after the atom they are bonded to."""
  s = input_names_str()
  m = model_from_str(s)
  h = reduce_switch.hierarchy_with_hydrogens(
    pdb_hierarchy    = m.get_hierarchy(),
    crystal_symmetry = m.crystal_symmetry())
  h_model = model_from_str(h.as_pdb_string(
    crystal_symmetry=m.crystal_symmetry()))
  added = reduce_switch.add_hydrogens(model_from_str(s), old=False,
    log=null_out())
  # supplied H on the renamed atoms
  kept = reduce_switch.add_hydrogens(model_from_str(added.model_as_pdb()),
    old=False, keep_existing_H=True, log=null_out())
  expected = with_altlocs(ALL_INPUT_NAMES, ("",))
  for model in (h_model, added, kept):
    check_input_names(model, s, expected)
  # the check leaves the names alone, and misses no name
  check_input_names(added, s, expected)
  for atom in added.get_hierarchy().atoms():
    if (atom.name == " OE1" and
        atom.parent().parent().resseq_as_int() == 190):
      atom.name = " OX1"
  try: check_input_names(added, s, expected)
  except AssertionError as e:
    assert str(e) == str([((190, "", " OE1"), -1), ((190, "", " OX1"), 1)]), e
  else: raise RuntimeError("a wrong heavy-atom name passed")
  print("test_input_atom_names_kept OK")

def _input_names_lines(s, select, change):
  """s with change(line) -> [lines] in the place of each atom line that
  select(resseq, name) takes"""
  result = []
  for line in s.splitlines():
    if (line.startswith(("ATOM", "HETATM")) and
        select(int(line[22:26]), line[12:16].strip())):
      result.extend(change(line))
    else:
      result.append(line)
  return "\n".join(result) + "\n"

def _in_altloc(line, altloc, occ=None, dx=0., xyz=None, name=None,
    element=None):
  x, y, z = xyz or [float(line[i:i+8]) for i in (30, 38, 46)]
  return "%s%s%s%s%8.3f%8.3f%8.3f%s%s%s" % (line[:12],
    line[12:16] if name is None else name, altloc, line[17:30], x + dx, y, z,
    line[54:60] if occ is None else "%6.2f" % occ, line[60:76],
    line[76:] if element is None else element.rjust(2))

def test_input_atom_names_h_in_other_groups():
  """The same where an H is not in the atom group of its parent: with
  shared parents placement puts the H into the lettered groups. The H found
  by its bond gets its parent's name."""
  s = input_names_str()
  # the carbonyl O of Arg 189 and Phe 191 in A and B: the H are in A and B
  split_o = _input_names_lines(s,
    lambda resseq, name: resseq in INPUT_NAMES_PAIRS and name == "O",
    lambda l: [_in_altloc(l, "A", 0.5), _in_altloc(l, "B", 0.5, dx=0.2)])
  added = reduce_switch.add_hydrogens(model_from_str(split_o), old=False,
    log=null_out())
  check_input_names(added, split_o, with_altlocs(ALL_INPUT_NAMES, "AB"))
  print("test_input_atom_names_h_in_other_groups OK")

def test_input_atom_names_h_in_blank_group():
  """The reverse: the atoms of the pairs in A only, their H placed in the
  blank group."""
  s = input_names_str()
  pairs_a = _input_names_lines(s,
    lambda resseq, name: name in INPUT_NAMES_PAIRS.get(resseq, ()),
    lambda l: [_in_altloc(l, "A")])
  added = reduce_switch.add_hydrogens(model_from_str(pairs_a), old=False,
    log=null_out())
  check_input_names(added, pairs_a, with_altlocs(ALL_INPUT_NAMES, ("",)))
  print("test_input_atom_names_h_in_blank_group OK")

def test_input_atom_names_one_conformer_exchanged():
  """The pairs in A and B, with the names of B as IUPAC has them (B at the
  partner's site of A, 0.1 A off): only A is exchanged in processing, and
  only A gets its names back."""
  s = input_names_str()
  sites = dict(((int(l[22:26]), l[12:16].strip()),
    [float(l[i:i+8]) for i in (30, 38, 46)]) for l in s.splitlines()
    if l.startswith("ATOM"))
  def partner(resseq, name):
    return sites[resseq, name[:-1] + {"1": "2", "2": "1"}[name[-1]]]
  both = _input_names_lines(s,
    lambda resseq, name: name in INPUT_NAMES_PAIRS.get(resseq, ()),
    lambda l: [_in_altloc(l, "A", 0.5), _in_altloc(l, "B", 0.5, dx=0.1,
      xyz=partner(int(l[22:26]), l[12:16].strip()))])
  added = reduce_switch.add_hydrogens(model_from_str(both), old=False,
    log=null_out())
  check_input_names(added, both, with_altlocs(ALL_INPUT_NAMES, "AB"))
  print("test_input_atom_names_one_conformer_exchanged OK")

def test_input_atom_names_supplied_h_and_d():
  """Supplied H in A and D in B on the blank NH1 and NH2 of Arg 189, kept,
  with nuclear distances: each keeps the name of its N."""
  s = input_names_str()
  with_h = reduce_switch.add_hydrogens(model_from_str(s), old=False,
    log=null_out()).model_as_pdb()
  hh = ("HH11", "HH12", "HH21", "HH22")
  h_and_d = _input_names_lines(with_h,
    lambda resseq, name: resseq == 189 and name in hh,
    lambda l: [_in_altloc(l, "A", 0.5), _in_altloc(l, "B", 0.5,
      name="D" + l[13:16], element="D")])
  kept = reduce_switch.add_hydrogens(model_from_str(h_and_d), old=False,
    keep_existing_H=True, nuclear=True, log=null_out())
  expected = with_altlocs(hh, "A") + [(resseq, "B", "D", "D" + name[1:],
    parent) for resseq, _, _, name, parent in with_altlocs(hh, "A")]
  expected += with_altlocs(("HD1", "HD2", "HE1", "HE2"), ("",))
  check_input_names(kept, h_and_d, expected, nuclear=True)
  print("test_input_atom_names_supplied_h_and_d OK")

def input_names_methyl_str():
  """Cut from 5cvr, with CD1 and CD2 of Leu 98 and CG1 and CG2 of Val 99
  named the other way round (constructed: not as deposited)."""
  return """\
ATOM    400  N   ASP A  97      -4.776  24.483 -22.775  1.00101.10           N
ATOM    401  CA  ASP A  97      -4.804  25.906 -23.096  1.00100.27           C
ATOM    402  C   ASP A  97      -5.969  26.622 -22.406  1.00104.26           C
ATOM    403  O   ASP A  97      -7.050  26.061 -22.229  1.00112.54           O
ATOM    404  CB  ASP A  97      -4.875  26.114 -24.615  1.00100.55           C
ATOM    405  CG  ASP A  97      -3.705  25.461 -25.357  1.00 99.29           C
ATOM    406  OD1 ASP A  97      -2.984  24.640 -24.745  1.00 96.76           O
ATOM    407  OD2 ASP A  97      -3.509  25.747 -26.562  1.00102.53           O
ATOM    408  N   LEU A  98      -5.717  27.865 -22.006  1.00 96.18           N
ATOM    409  CA  LEU A  98      -6.724  28.742 -21.422  1.00 99.42           C
ATOM    410  C   LEU A  98      -7.241  29.741 -22.471  1.00 95.24           C
ATOM    411  O   LEU A  98      -6.486  30.180 -23.335  1.00100.93           O
ATOM    412  CB  LEU A  98      -6.134  29.472 -20.216  1.00109.95           C
ATOM    413  CG  LEU A  98      -7.099  30.195 -19.280  1.00120.34           C
ATOM    414  CD2 LEU A  98      -8.207  29.262 -18.808  1.00123.77           C
ATOM    415  CD1 LEU A  98      -6.344  30.737 -18.089  1.00120.19           C
ATOM    416  N   VAL A  99      -8.518  30.101 -22.387  1.00 91.22           N
ATOM    417  CA  VAL A  99      -9.184  30.857 -23.447  1.00 94.21           C
ATOM    418  C   VAL A  99      -9.892  32.123 -22.950  1.00103.93           C
ATOM    419  O   VAL A  99     -10.846  32.054 -22.166  1.00112.91           O
ATOM    420  CB  VAL A  99     -10.229  29.974 -24.172  1.00 91.91           C
ATOM    421  CG2 VAL A  99     -11.083  30.799 -25.129  1.00 91.13           C
ATOM    422  CG1 VAL A  99      -9.553  28.824 -24.889  1.00 85.86           C
ATOM    423  N   GLY A 100      -9.443  33.282 -23.425  1.00 98.40           N
ATOM    424  CA  GLY A 100     -10.078  34.529 -23.040  1.00102.29           C
ATOM    425  C   GLY A 100      -9.074  35.579 -22.609  1.00 99.56           C
ATOM    426  O   GLY A 100      -9.442  36.713 -22.303  1.00104.61           O
END
"""

def _h_keys(model):
  return Counter((a.parent().parent().resseq_as_int(), a.parent().altloc,
    a.element.strip(), a.name.strip())
    for a in model.get_hierarchy().atoms() if a.element_is_hydrogen())

def test_input_atom_names_supplied_digit_first():
  """Supplied H and D named with the digit first (1HH1 on NH1 of Arg, 2HD1
  on CD1 of Leu, 3HG2 on CG2 of Val), kept: each is named after the atom it
  is bonded to as the input names it, also when read from the PDB file
  again. A control: the same with the H replaced."""
  digit_last = {189: ("HH11", "HH12", "HH21", "HH22"),
    98: tuple("HD%d%d" % (i, j) for i in (1, 2) for j in (1, 2, 3)),
    99: tuple("HG%d%d" % (i, j) for i in (1, 2) for j in (1, 2, 3))}
  heavy = {"HH": "NH", "HD": "CD", "HG": "CG"}
  for s in (input_names_str(), input_names_methyl_str()):
    with_h = reduce_switch.add_hydrogens(model_from_str(s), old=False,
      log=null_out()).model_as_pdb()
    here = sorted(set(digit_last).intersection(
      int(l[22:26]) for l in s.splitlines() if l.startswith("ATOM")))
    for isotope in "HD":
      nuclear = isotope == "D"
      # HH12 as 2HH1 or 2DH1, at the site of the H
      supplied = _input_names_lines(with_h,
        lambda resseq, name: name in digit_last.get(resseq, ()),
        lambda l: [_in_altloc(l, " ", name=l[15] + isotope + l[13:15],
          element=isotope)])
      expected = [(resseq, "", isotope, name[3] + isotope + name[1:3],
        heavy[name[:2]] + name[2]) for resseq in here
        for name in digit_last[resseq]]
      control = [(resseq, "", "H", name, heavy[name[:2]] + name[2])
        for resseq in here for name in digit_last[resseq]]
      assert len(expected) == len(control) == (4 if 189 in here else 12)
      for keep, names in ((True, expected), (False, control)):
        placed = reduce_switch.add_hydrogens(model_from_str(supplied),
          old=False, keep_existing_H=keep, nuclear=nuclear, log=null_out())
        # each supplied H and D is there, once, as that element
        if keep: assert _h_keys(placed) == _h_keys(model_from_str(supplied))
        else: assert set(_h_keys(placed).values()) == set([1])
        for model in (placed, model_from_str(placed.model_as_pdb())):
          assert _h_keys(model) == _h_keys(placed)
          check_input_names(model, s, names, nuclear=nuclear, residues=here)
          # every H and D of the model on one atom
          parents = input_names_h_parents(model, nuclear, residues=None)
          assert sorted(parents) == sorted(_h_keys(model))
          for key, found in parents.items():
            assert len(found) == 1 and found[0][1] < 1.3, (key, found)
  print("test_input_atom_names_supplied_digit_first OK")

if __name__ == "__main__":
  test_adds_hydrogens()
  test_dispatcher_explicit_reduce2()
  test_dispatcher_default_uses_switch()
  test_dispatcher_reduce1()
  test_get_nqh_flips_requires_h()
  test_get_nqh_flips_detects_flip()
  test_clashscore2_delegates()
  test_clashscore2_ignore_missing_restraints()
  test_clash_no_h_reduce2()
  test_clash_scores_existing_h_reduce2()
  test_flip_nqh_skips_h_less_model_reduce2()
  test_flip_nqh_applies_reduce2_flip()
  test_flip_nqh_use_ncs_without_groups_reduce2()
  test_rsr_per_cycle_clashscore_keeps_h_reduce2()
  test_clash_stripped_h_scores_own_h_reduce2()
  test_clash_h_bond_lengths_and_table_reduce2()
  test_molprobity_validation_adds_h_reduce2()
  test_reduce2_flips_applies_wholesale()
  test_his_protonation_without_flips()
  test_symmetry_copies_option()
  test_metal_amine_option()
  test_new_options_default_off()
  test_flips_from_final_model()
  test_ion_lock_without_flips()
  test_hierarchy_with_hydrogens_his()
  test_add_hydrogens_his()
  test_add_hydrogens_keeps_supplied_his_h()
  test_metal_contact_symmetry()
  test_input_atom_names_kept()
  test_input_atom_names_h_in_other_groups()
  test_input_atom_names_h_in_blank_group()
  test_input_atom_names_one_conformer_exchanged()
  test_input_atom_names_supplied_h_and_d()
  test_input_atom_names_supplied_digit_first()
  print("OK")
