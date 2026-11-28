from __future__ import absolute_import, division, print_function
import gc, sys, time, weakref
import iotbx.pdb
import mmtbx.model
from libtbx.utils import null_out
from mmtbx.hydrogens import reduce_hydrogen, riding
from mmtbx.hydrogens.tst_add_hydrogen_9 import pdb_str_001, pdb_str_004
from mmtbx.regression.tst_reduce2_metal_thiol import m_zn_fixture

'''
place_hydrogens._select_model(): placement removes H from the processed model
(H without parameterization in _run(), H on linked atoms in
exclude_H_on_links()). The selected model's riding H manager takes the new
model's restraints; the model selected from is left as it was, unless it is the one _run() built and
_run() is still at work; a superseded model is not kept alive by the placer.
'''

def run():
  test_caller_model_untouched()
  test_error_in_select()
  test_selected_riding_manager()
  test_superseded_model_released()
  test_result_untouched_after_run()

# ------------------------------------------------------------------------------

# pdb_str_004 with both HA of GLY 10: HA3 is on the side of the link to ADM C1
gly_ha = '''\
ATOM      5  HA2 GLY B  10       1.894 -10.664  -3.059  1.00 23.42           H
ATOM      6  HA3 GLY B  10       3.280 -10.020  -3.243  1.00 23.42           H
TER
'''

def heavy_model(pdb_str):
  pdb_inp = iotbx.pdb.input(lines=pdb_str.split("\n"), source_info=None)
  model = mmtbx.model.manager(model_input=pdb_inp, log=null_out())
  return model.select(~model.get_hd_selection())

def rc_values(rc):
  if rc is None: return None
  return tuple(getattr(rc, name) for name in
    ('ih', 'a0', 'a1', 'a2', 'a3', 'a', 'b', 'h', 'n', 'disth', 'htype'))

# ------------------------------------------------------------------------------

def test_caller_model_untouched():
  '''
  exclude_H_on_links() on a processed model handed in by the caller: the
  caller's model keeps its restraints manager and its riding H manager.
  '''
  pdb_str = pdb_str_004.replace('TER\n', gly_ha, 1)
  assert pdb_str.count(' HA') == 2
  pdb_inp = iotbx.pdb.input(lines=pdb_str.split("\n"), source_info=None)
  src = mmtbx.model.manager(model_input=pdb_inp, log=null_out())
  src.process(make_restraints=True, pdb_interpretation_params=
    reduce_hydrogen.get_reduce_pdb_interpretation_params(False))
  src.setup_riding_h_manager(idealize=False)
  rider = src.get_riding_h_manager()
  geometry = src.get_restraints_manager().geometry
  n_atoms = src.size()
  placer = reduce_hydrogen.place_hydrogens(model=src)
  placer.exclude_H_on_links()
  result = placer.get_model()
  assert result is not src
  assert result.size() == n_atoms - 1, (result.size(), n_atoms)
  assert src.size() == n_atoms
  assert src.restraints_manager_available()
  assert src.get_restraints_manager().geometry is geometry
  assert src.get_riding_h_manager() is rider
  assert rider.geometry_restraints is geometry
  copy = rider.deep_copy()
  assert len(copy.h_parameterization) == n_atoms
  # and the selected model has its own
  assert result.get_riding_h_manager() is not rider
  assert result.get_riding_h_manager().geometry_restraints is \
    result.get_restraints_manager().geometry

# ------------------------------------------------------------------------------

def test_error_in_select():
  '''
  An exception while the riding H manager is selected: the placer still has
  the model it selected from, with both managers.
  '''
  seen = []
  original = riding.manager.select
  def failing(self, *args, **kwds):
    seen.append(1)
    raise MemoryError('injected')
  placer = reduce_hydrogen.place_hydrogens(model=heavy_model(pdb_str_004))
  riding.manager.select = failing
  try:
    try: placer.run()
    except MemoryError as e: assert str(e) == 'injected'
    else: raise AssertionError('no exception')
  finally:
    riding.manager.select = original
  assert seen
  model = placer.model
  assert model.restraints_manager_available()
  rider = model.get_riding_h_manager()
  assert rider is not None
  assert rider.geometry_restraints is model.get_restraints_manager().geometry
  # GLY HA3, which the link removes, is still there
  names = [a.name.strip() for a in model.get_hierarchy().atoms()
           if a.parent().resname == 'GLY']
  assert 'HA3' in names, names
  assert len(rider.deep_copy().h_parameterization) == model.size()

# ------------------------------------------------------------------------------

def test_selected_riding_manager():
  '''
  At both sites the riding H manager of the selected model equals the one
  model.select() gives, and holds the selected model's geometry.
  '''
  for pdb_str, site in ((pdb_str_001, '_run'),
                        (pdb_str_004, 'exclude_H_on_links')):
    sites = []
    original = reduce_hydrogen.place_hydrogens._select_model
    def checked(self, selection):
      sites.append(sys._getframe(1).f_code.co_name)
      old = self.model
      reference = old.select(selection)
      original(self, selection)
      new = self.model
      assert new is not old
      # _run() built the old model: its restraints are released
      assert not old.restraints_manager_available()
      assert old.get_riding_h_manager() is None
      assert new.size() == reference.size() < old.size()
      ref_rider = reference.get_riding_h_manager()
      rider = new.get_riding_h_manager()
      assert rider is not None and ref_rider is not None
      assert rider.geometry_restraints is new.get_restraints_manager().geometry
      assert [rc_values(rc) for rc in rider.h_parameterization] == \
        [rc_values(rc) for rc in ref_rider.h_parameterization]
      assert [rc.ih for rc in rider.parameterization_cpp] == \
        [rc.ih for rc in ref_rider.parameterization_cpp]
      assert len(rider.parameterization_cpp) > 0
      assert list(rider.hd_selection) == list(ref_rider.hd_selection)
      assert list(rider.not_hd_selection) == list(ref_rider.not_hd_selection)
      assert list(rider.pdb_hierarchy.atoms().extract_xyz()) == \
        list(ref_rider.pdb_hierarchy.atoms().extract_xyz())
      assert [a.id_str() for a in rider.pdb_hierarchy.atoms()] == \
        [a.id_str() for a in ref_rider.pdb_hierarchy.atoms()]
    reduce_hydrogen.place_hydrogens._select_model = checked
    try:
      placer = reduce_hydrogen.place_hydrogens(model=heavy_model(pdb_str))
      placer.run()
    finally:
      reduce_hydrogen.place_hydrogens._select_model = original
    assert site in sites, (site, sites)

# ------------------------------------------------------------------------------

def test_superseded_model_released():
  '''
  The caller keeps the placer and the result. The model that placement
  processed, and its geometry, are released once a deletion has replaced it:
  with an early deletion (HG of a Cys bound to Zn, 12 -> 11 atoms, a plain
  select before the riding H manager exists) and without one (the two sites of
  _select_model()).
  '''
  for pdb_str, n_removed, early in ((m_zn_fixture, 1, True),
                                    (pdb_str_001, None, False),
                                    (pdb_str_004, None, False)):
    seen = {}
    original = reduce_hydrogen.place_hydrogens.exclude_H_on_metal_thiolates
    def watched(self):
      model = self.model
      seen['model'] = weakref.ref(model)
      seen['geometry'] = weakref.ref(model.get_restraints_manager().geometry)
      seen['size'] = model.size()
      original(self)
      seen['early'] = self.model is not model
      if seen['early']: seen['size_after'] = self.model.size()
    reduce_hydrogen.place_hydrogens.exclude_H_on_metal_thiolates = watched
    try:
      placer = reduce_hydrogen.place_hydrogens(model=heavy_model(pdb_str))
      placer.run()
    finally:
      reduce_hydrogen.place_hydrogens.exclude_H_on_metal_thiolates = original
    result = placer.get_model()
    assert seen['early'] == early, seen
    if early:
      assert (seen['size'], seen['size_after']) == (12, 11), seen
    assert result.size() < seen['size'], (result.size(), seen['size'])
    gc.collect()
    assert seen['model']() is None, 'superseded model alive'
    assert seen['geometry']() is None, 'superseded geometry alive'
    # the result is whole
    assert result.restraints_manager_available()
    assert result.get_riding_h_manager().geometry_restraints is \
      result.get_restraints_manager().geometry
    assert placer.get_model() is result

# ------------------------------------------------------------------------------

def test_result_untouched_after_run():
  '''
  After run() the model is the caller's: a later select by the placer leaves
  it whole.
  '''
  placer = reduce_hydrogen.place_hydrogens(model=heavy_model(pdb_str_004))
  placer.run()
  result = placer.get_model()
  rider = result.get_riding_h_manager()
  geometry = result.get_restraints_manager().geometry
  selection = ~result.selection('name HA2')
  assert selection.count(False) == 1
  placer._select_model(selection)
  assert placer.get_model() is not result
  assert placer.get_model().size() == result.size() - 1
  assert result.restraints_manager_available()
  assert result.get_restraints_manager().geometry is geometry
  assert result.get_riding_h_manager() is rider
  assert rider.geometry_restraints is geometry

# ------------------------------------------------------------------------------

if (__name__ == "__main__"):
  t0 = time.time()
  run()
  print("OK. Time: %8.3f"%(time.time()-t0))
