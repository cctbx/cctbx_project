from __future__ import absolute_import, division, print_function
'''
Tests for the cryo-EM (real-space map) branch of validate_ligands.

The maps are simulated: Fcalc from a model, FFT'd and sigma-scaled, wrapped in a
map_manager. Building the map from a *perturbed* model (ligand deleted) while
the tool correlates against the *correct* model is what makes the RSCC
discriminating, so these tests check both ends of the scale, not just that a
number comes out.
'''
import os
import time
import iotbx.pdb
import mmtbx.model
from cctbx import maptbx, miller
from iotbx.map_manager import map_manager as map_manager_class
from libtbx.test_utils import approx_equal
from libtbx.utils import null_out, Sorry
from mmtbx.regression.tst_validate_ligands import find_lr
from mmtbx.validation import validate_ligands as vlmod

from rdkit import RDLogger
lg = RDLogger.logger()
lg.setLevel(RDLogger.CRITICAL)  # Only show critical errors

D_MIN = 3.0
LIG_SEL = 'chain A and resseq 1 and resname GOL'

# ------------------------------------------------------------------------------

def run():
  run_test28()
  run_test29()
  run_test30()
  run_test31()
  run_test32()
  run_test33()
  run_test34()
  run_test35()
  run_test36()
  run_test37()
  run_test38()
  run_test43()
  run_test45()
  run_test46()
  run_test47()
  run_test50()
  run_test51()
  run_test52()
  run_test53()
  run_test54()
  run_test55()

# ------------------------------------------------------------------------------

# A glycerol with a short poly-ALA alongside it: the peptide gives the ligand an
# environment, so the 'sites' RSCC has something to be computed over. ALA 100 CB
# sits ~3.1 A from GOL O2, inside the default within_radius of 3.0 A.
_map_pdb_str = '''
CRYST1   30.000   40.000   30.000  90.00  90.00  90.00 P 1
HETATM    1  C1  GOL A   1       5.578   9.079   8.959  1.00 20.00           C
HETATM    2  C2  GOL A   1       5.404  10.193   9.989  1.00 20.00           C
HETATM    3  C3  GOL A   1       4.003  10.183  10.608  1.00 20.00           C
HETATM    4  O1  GOL A   1       5.482   7.794   9.563  1.00 20.00           O
HETATM    5  O2  GOL A   1       5.628  11.463   9.370  1.00 20.00           O
HETATM    6  O3  GOL A   1       3.905  11.289  11.512  1.00 20.00           O
ATOM      7  N   ALA A 100       7.700  15.050   8.400  1.00 20.00           N
ATOM      8  CA  ALA A 100       6.400  15.450   8.900  1.00 20.00           C
ATOM      9  C   ALA A 100       5.700  16.250   7.900  1.00 20.00           C
ATOM     10  O   ALA A 100       4.900  17.150   8.200  1.00 20.00           O
ATOM     11  CB  ALA A 100       5.628  14.350   9.370  1.00 20.00           C
ATOM     12  N   ALA A 101       6.100  15.950   6.650  1.00 20.00           N
ATOM     13  CA  ALA A 101       5.500  16.750   5.600  1.00 20.00           C
ATOM     14  C   ALA A 101       6.400  17.950   5.300  1.00 20.00           C
ATOM     15  O   ALA A 101       7.500  17.950   5.850  1.00 20.00           O
ATOM     16  CB  ALA A 101       5.300  15.900   4.350  1.00 20.00           C
ATOM     17  N   ALA A 102       6.000  18.950   4.500  1.00 20.00           N
ATOM     18  CA  ALA A 102       6.800  20.150   4.200  1.00 20.00           C
ATOM     19  C   ALA A 102       6.000  21.150   3.400  1.00 20.00           C
ATOM     20  O   ALA A 102       4.800  21.050   3.300  1.00 20.00           O
ATOM     21  CB  ALA A 102       7.300  20.800   5.480  1.00 20.00           C
'''

# ------------------------------------------------------------------------------

def _model(pdb_str=_map_pdb_str):
  pdb_inp = iotbx.pdb.input(lines=pdb_str.split('\n'), source_info=None)
  model = mmtbx.model.manager(model_input=pdb_inp, log=null_out())
  model.process(make_restraints=True)
  model.setup_scattering_dictionaries(scattering_table='electron')
  return model


def _simulated_map_manager(model, omit_selection=None, d_min=D_MIN):
  '''Fcalc map from the model, optionally with `omit_selection` deleted.

  The gridding is the same either way, so the resulting map_manager is directly
  comparable with one built from the full model.
  '''
  xrs = model.get_xray_structure()
  cg = maptbx.crystal_gridding(
    unit_cell        = xrs.unit_cell(),
    space_group_info = xrs.space_group_info(),
    symmetry_flags   = maptbx.use_space_group_symmetry,
    step             = 0.6)
  if omit_selection is not None:
    xrs = xrs.select(~model.selection(omit_selection))
  fft_map = miller.fft_map(
    crystal_gridding     = cg,
    fourier_coefficients = xrs.structure_factors(d_min=d_min).f_calc())
  fft_map.apply_sigma_scaling()
  map_data = fft_map.real_map_unpadded()
  return map_manager_class(
    map_data                   = map_data,
    unit_cell_grid             = map_data.all(),
    unit_cell_crystal_symmetry = model.crystal_symmetry(),
    wrapping                   = True)


def _map_manager_and_vl(omit_selection=None, resolution=D_MIN):
  model = _model()
  mm = _simulated_map_manager(model, omit_selection=omit_selection)
  params = vlmod.master_params().extract().validate_ligands
  params.ligand_code = []
  params.resolution = resolution
  vl = vlmod.manager(model=model, fmodel=None, map_manager=mm, params=params,
                     log=null_out())
  vl.run()
  return model, mm, vl

# ------------------------------------------------------------------------------

def run_test28():
  '''A ligand that is genuinely in the map scores high, and the map path fills
  in the site and per-fragment CCs rather than leaving them None.'''
  print('test28')
  model, mm, vl = _map_manager_and_vl()
  lr = find_lr(vl, LIG_SEL)
  ccs = lr.get_ccs()
  assert ccs is not None
  assert ccs.rscc > 0.9, ccs.rscc
  assert ccs.rscc_sites is not None
  assert ccs.rscc_sites > 0.9, ccs.rscc_sites
  assert ccs.frag_ccs, ccs.frag_ccs
  assert len(ccs.frag_ccs) == len(lr.ligand_rigid_components_isels)

# ------------------------------------------------------------------------------

def run_test29():
  '''A ligand that is not in the map at all must score below the highlight
  cutoff; the mask must not be so wide that neighbouring density carries it.'''
  print('test29')
  model, mm, vl = _map_manager_and_vl(omit_selection=LIG_SEL)
  lr = find_lr(vl, LIG_SEL)
  ccs = lr.get_ccs()
  assert ccs is not None
  assert ccs.rscc < 0.6, ccs.rscc
  # the environment is present in that map, so its RSCC stays high:
  assert ccs.rscc_sites > 0.9, ccs.rscc_sites

# ------------------------------------------------------------------------------

def run_test30():
  '''Reflections and a map together should raise a Sorry.'''
  print('test30')
  model = _model()
  mm = _simulated_map_manager(model)
  params = vlmod.master_params().extract().validate_ligands
  params.resolution = D_MIN
  try:
    vlmod.manager(model=model, fmodel='not-an-fmodel', map_manager=mm,
                  params=params, log=null_out())
  except Sorry as e:
    assert 'map' in str(e).lower(), str(e)
  else:
    raise AssertionError('expected Sorry for fmodel + map_manager')

# ------------------------------------------------------------------------------

def run_test31():
  '''The two mask radii are deliberately different; guard against silent drift.'''
  print('test31')
  assert approx_equal(vlmod.CC_MASK_RADIUS_MAP, 2.0)
  assert approx_equal(vlmod.CC_MASK_RADIUS_XRAY, 1.5)

# ------------------------------------------------------------------------------

def run_test32():
  '''End to end through the Program: a map on the command line works, and the
  resolution is taken from the map when it is not supplied.'''
  print('test32')
  from iotbx.cli_parser import run_program
  from mmtbx.programs import validate_ligands as val_lig

  model = _model()
  mm = _simulated_map_manager(model)
  pdb_fn = 'tst_validate_ligands_4.pdb'
  map_fn = 'tst_validate_ligands_4.map'
  with open(pdb_fn, 'w') as fh:
    fh.write(_map_pdb_str)
  mm.write_map(map_fn)
  try:
    result = run_program(
      program_class = val_lig.Program,
      args          = [pdb_fn, map_fn, 'run_reduce2=False'],
      logger        = null_out())
    lr = find_lr(result.ligand_manager, LIG_SEL)
    ccs = lr.get_ccs()
    assert ccs is not None and ccs.rscc is not None
    assert ccs.rscc > 0.9, ccs.rscc
  finally:
    for fn in (pdb_fn, map_fn):
      if os.path.isfile(fn):
        os.remove(fn)

# ------------------------------------------------------------------------------

def run_test33():
  '''A map plus reflection data is rejected up front.'''
  print('test33')
  from iotbx.cli_parser import run_program
  from mmtbx.programs import validate_ligands as val_lig

  model = _model()
  mm = _simulated_map_manager(model)
  xrs = model.get_xray_structure()
  f_obs = abs(xrs.structure_factors(d_min=D_MIN).f_calc())
  f_obs = f_obs.set_observation_type_xray_amplitude()

  pdb_fn = 'tst_validate_ligands_4b.pdb'
  map_fn = 'tst_validate_ligands_4b.map'
  mtz_fn = 'tst_validate_ligands_4b.mtz'
  with open(pdb_fn, 'w') as fh:
    fh.write(_map_pdb_str)
  mm.write_map(map_fn)
  f_obs.as_mtz_dataset(column_root_label='FOBS').mtz_object().write(mtz_fn)
  try:
    try:
      run_program(
        program_class = val_lig.Program,
        args          = [pdb_fn, map_fn, mtz_fn, 'run_reduce2=False'],
        logger        = null_out())
    except Sorry as e:
      assert 'map' in str(e).lower(), str(e)
    else:
      raise AssertionError('expected Sorry for map + reflection data')
  finally:
    for fn in (pdb_fn, map_fn, mtz_fn):
      if os.path.isfile(fn):
        os.remove(fn)

# ------------------------------------------------------------------------------

def run_test34():
  '''A cryo-EM model with only a dummy CRYST1 must stay in the map frame.

  Deposited cryo-EM models routinely carry "CRYST1 1 1 1 P 1", which is no
  symmetry at all. reduce2 then boxes the model in P1 and moves the coordinates
  into that box; map_model_manager relabels the model with the map's symmetry
  afterwards but does not move it back, so the model ends up far from the
  density and every correlation collapses to ~0. Observed on 9c4o/emd_45192:
  RSCC 0.90 with run_reduce2=False, 0.00 with it on.
  '''
  print('test34')
  from iotbx.cli_parser import run_program
  from mmtbx.programs import validate_ligands as val_lig

  # map is built in the real cell; the model on disk advertises none of it
  model = _model()
  mm = _simulated_map_manager(model)
  dummy_cryst1 = _map_pdb_str.replace(
    'CRYST1   30.000   40.000   30.000  90.00  90.00  90.00 P 1',
    'CRYST1    1.000    1.000    1.000  90.00  90.00  90.00 P 1')
  assert 'CRYST1    1.000' in dummy_cryst1

  pdb_fn = 'tst_validate_ligands_4c.pdb'
  map_fn = 'tst_validate_ligands_4c.map'
  with open(pdb_fn, 'w') as fh:
    fh.write(dummy_cryst1)
  mm.write_map(map_fn)
  try:
    result = run_program(
      program_class = val_lig.Program,
      # run_reduce2 left at its default (True): that is what triggers the move
      args          = [pdb_fn, map_fn,
                       'validate_ligands.resolution=%s' % D_MIN],
      logger        = null_out())
    lr = find_lr(result.ligand_manager, LIG_SEL)
    ccs = lr.get_ccs()
    assert ccs is not None and ccs.rscc is not None
    assert ccs.rscc > 0.9, ccs.rscc
  finally:
    for fn in (pdb_fn, map_fn):
      if os.path.isfile(fn):
        os.remove(fn)

# ------------------------------------------------------------------------------

def run_test35():
  '''
  Ligand interaction profile with a map: the map's box is not a lattice, so no
  symmetry copies (no probe2 copies, no pnp symmetry contacts). EDO in a 6 A cell,
  H-bonded to its own lattice copies: two symmetry H-bonds without a map, none
  with one.
  '''
  print('test35')
  from mmtbx.regression import tst_ligand_interactions as T
  model = T.get_model(T.sym_model_str.split('\n'))
  sel = 'chain A and resseq 1 and resname EDO'
  res = {}
  for with_map in (False, True):
    params = vlmod.master_params().extract().validate_ligands
    params.ligand_code = []
    params.resolution = D_MIN
    params.interactions = True
    mm = _simulated_map_manager(model) if with_map else None
    vl = vlmod.manager(model=model, fmodel=None, map_manager=mm, params=params,
                       log=null_out())
    vl.run()
    lr = find_lr(vl, sel)
    r = lr.get_interactions()
    assert r['status'] == 'ok', r
    assert r['symmetry'] is (not with_map)
    res[with_map] = r
  off, on = res[True], res[False]
  assert on['counts']['symmetry_contacts'] > 0 and on['counts']['hbond'] == 2
  assert [e for e in on['entries'] if e['symop']]
  assert on['profile']['probe_symmetry'] is not None
  assert off['counts']['symmetry_contacts'] == 0 and off['counts']['hbond'] == 0
  assert [e for e in off['entries'] if e['symop']] == []
  assert off['profile']['probe_symmetry'] is None
  assert off['validate_ligands_counts']['n_hbonds'] == 0
  assert off['validate_ligands_counts']['n_clashes_sym'] == 0
  # validate_ligands' own columns agree with the profile's pnp counts
  assert on['validate_ligands_counts']['n_hbonds'] == 2

def run_test36():
  '''Through the Program: map input sets ligand_interactions.symmetry = False.'''
  print('test36')
  from iotbx.cli_parser import run_program
  from mmtbx.programs import validate_ligands as val_lig
  model = _model()
  mm = _simulated_map_manager(model)
  pdb_fn = 'tst_validate_ligands_4d.pdb'
  map_fn = 'tst_validate_ligands_4d.map'
  json_fn = 'tst_validate_ligands_4d_ligand_interactions.json'
  with open(pdb_fn, 'w') as fh:
    fh.write(_map_pdb_str)
  mm.write_map(map_fn)
  try:
    result = run_program(
      program_class = val_lig.Program,
      args          = [pdb_fn, map_fn, 'interactions=True',
                       'validate_ligands.resolution=%s' % D_MIN],
      logger        = null_out())
    assert result.ligand_manager.params.ligand_interactions.symmetry is False
    r = find_lr(result.ligand_manager, LIG_SEL).get_interactions()
    assert r['status'] == 'ok' and r['symmetry'] is False, r
    assert r['profile']['probe_symmetry'] is None
    assert os.path.isfile(json_fn)
  finally:
    for fn in (pdb_fn, map_fn, json_fn):
      if os.path.isfile(fn):
        os.remove(fn)

def run_test37():
  '''
  validate_ligands' own overlap and H-bond columns with a map: contacts across the
  map's box (its crystal symmetry, not a lattice) are not counted, with the
  interaction profile off too, and the log says so. The EDO in a 6 A cell reaches
  the box edge: its two H-bonds to its lattice copies count without a map (as
  before; X-ray runs unchanged), not with one (before this change: 2).
  '''
  print('test37')
  from six.moves import cStringIO as StringIO
  from mmtbx.regression import tst_ligand_interactions as T
  model = T.get_model(T.sym_model_str.split('\n'))
  sel = 'chain A and resseq 1 and resname EDO'
  res = {}
  for with_map in (False, True):
    params = vlmod.master_params().extract().validate_ligands
    params.ligand_code = []
    params.resolution = D_MIN
    assert params.interactions is False
    mm = _simulated_map_manager(model) if with_map else None
    log = StringIO()
    vl = vlmod.manager(model=model, fmodel=None, map_manager=mm, params=params, log=log)
    vl.run()
    vl.show_nonbonded_overlaps()
    ov = find_lr(vl, sel).get_overlaps()
    res[with_map] = (ov.n_hbonds, ov.n_clashes_sym, log.getvalue())
  assert res[False][:2] == (2, 0), res[False][:2]
  assert res[True][:2] == (0, 0), res[True][:2]
  note = 'contacts across the map box'
  assert note in res[True][2] and note not in res[False][2]
  # the records themselves: none with an operator other than the identity
  from mmtbx.validation import ligand_interactions as LI
  o = LI.ligand_overlaps(model, sel, symmetry=False)
  assert [r for r in o.hbond_records + o.clash_records if r['symop'] not in ('', 'x,y,z')] == []

def run_test38():
  '''
  Model-only run, save_reduce2_model=True: the reduce2 P1 box is not written to
  <base>_newH.cif. No cell in, no cell out (also with a restraint file, which
  makes run() process the model first); a 1 1 1 P 1 placeholder is written
  back; a real cell is kept.
  '''
  print('test38')
  import libtbx.load_env
  from iotbx.cli_parser import run_program
  from mmtbx.programs import validate_ligands as val_lig
  real = 'CRYST1   30.000   40.000   30.000  90.00  90.00  90.00 P 1'
  dummy = 'CRYST1    1.000    1.000    1.000  90.00  90.00  90.00 P 1'
  gol_cif = libtbx.env.find_in_repositories(
    relative_path='chem_data/geostd/g/data_GOL.cif', test=os.path.isfile)
  cases = [('none',  _map_pdb_str.replace(real + '\n', ''), [],   None),
           ('dummy', _map_pdb_str.replace(real, dummy),     [],   (1, 1, 1)),
           ('real',  _map_pdb_str,                          [],   (30, 40, 30))]
  if gol_cif is None:
    print('  skipping restraint-file case: geostd not available')
  else:
    cases.append(('none_cif', cases[0][1], [gol_cif], None))
  for label, pdb_str, extra, abc in cases:
    pdb_fn = 'tst_validate_ligands_4e_%s.pdb' % label
    out_fn = 'tst_validate_ligands_4e_%s_newH.cif' % label
    with open(pdb_fn, 'w') as fh:
      fh.write(pdb_str)
    try:
      run_program(
        program_class = val_lig.Program,
        args          = [pdb_fn, 'save_reduce2_model=True'] + extra,
        logger        = null_out())
      inp = iotbx.pdb.input(out_fn)
      with open(out_fn) as fh:
        txt = fh.read()
      assert [e for e in inp.atoms().extract_element() if e.strip() == 'H'], label
      if abc is None:
        assert '_cell.length_a' not in txt, label
      else:
        cell = [l.split() for l in txt.splitlines()
                if l.startswith('_cell.length_')]
        assert approx_equal([float(v) for k, v in cell], abc), (label, cell)
    finally:
      for fn in (pdb_fn, out_fn):
        if os.path.isfile(fn):
          os.remove(fn)

_icode_cryst1 = 'CRYST1   40.000   40.000   40.000  90.00  90.00  90.00 P 1'

_icode_gol = [('C1', 6.578,  9.079, 4.959), ('C2', 6.404, 10.193, 5.989),
              ('C3', 5.003, 10.183, 6.608), ('O1', 6.482,  7.794, 5.563),
              ('O2', 6.628, 11.463, 5.370), ('O3', 4.905, 11.289, 7.512)]

def _icode_gol_lines(chain, resid, dx=0.0, occ=1.0, b=20.0, n_atoms=6,
                     altloc=' '):
  '''
  A glycerol (its first n_atoms atoms) with the residue number and insertion
  code given (five characters), shifted by dx.
  '''
  return ['HETATM%5d  %-3s%sGOL %s%s   %8.3f%8.3f%8.3f%6.2f%6.2f           %s'
          % (i + 1, name, altloc, chain, resid, x + dx, y, z, occ, b, name[0])
          for i, (name, x, y, z) in enumerate(_icode_gol[:n_atoms])]

def _icode_ala_lines(chain, resid):
  '''
  An alanine at least 5 A from the glycerol, with the residue number and
  insertion code given (five characters).
  '''
  return ['ATOM  %5d  %-3s ALA %s%s   %8.3f%8.3f%8.3f  1.00 30.00           %s'
          % (i + 1, name, chain, resid, x, y, z, name[0])
          for i, (name, x, y, z) in enumerate((
            ('N',  14.220, 4.050, 8.500), ('CA', 13.100, 4.900, 8.900),
            ('C',  11.900, 4.100, 9.400), ('O',  11.900, 2.900, 9.300),
            ('CB', 12.700, 5.800, 7.750)))]

def _icode_two_gol(first, second):
  '''
  Two glycerols in chain A, 15 A apart, with the residue numbers and insertion
  codes given (five characters each): the first complete, occupancy 1.00,
  B 20; the second without O3, occupancy 0.50, B 40.
  '''
  return ([_icode_cryst1] + _icode_gol_lines('A', first)
    + _icode_gol_lines('A', second, dx=15.0, occ=0.5, b=40.0, n_atoms=5))

def _icode_gol_ab(resid, dx=0.0):
  '''
  A glycerol in conformers A and B, 0.3 A apart, occupancy 0.50 each.
  '''
  return (_icode_gol_lines('A', resid, dx=dx, occ=0.5, altloc='A')
    + _icode_gol_lines('A', resid, dx=dx + 0.3, occ=0.5, altloc='B'))

def _icode_manager(lines):
  '''
  The manager after run() for the model given as lines.
  '''
  model = mmtbx.model.manager(
    model_input=iotbx.pdb.input(lines=lines, source_info=None), log=null_out())
  model.process(make_restraints=True)
  params = vlmod.master_params().extract().validate_ligands
  params.ligand_code = []
  vl = vlmod.manager(model=model, fmodel=None, map_manager=None, params=params,
                     log=null_out())
  vl.run()
  return vl

def _icode_sorry(lines):
  '''
  The message of the Sorry that stops the manager on the model given as lines.
  '''
  try:
    _icode_manager(lines)
  except Sorry as e:
    return str(e)
  raise AssertionError('no Sorry')

_icode_sel_str = 'chain A and resseq 1 and resname GOL '

_icode_last_line = ('The ligand is not validated as the model is. Changing its '
  'residue number, insertion code, chain id or altloc in the model file, so '
  'that it differs from any other atoms selected (not only in upper and lower '
  'case), avoids this.')

def run_test43():
  '''
  Two ligands that differ only in the insertion code (GOL A 1 and GOL A 1A)
  are two ligands: each result is that of its own atoms. In the control
  (GOL A 1 and GOL A 2) the selection strings are as they were.
  '''
  print('test43')
  from iotbx.cli_parser import run_program
  from mmtbx.programs import validate_ligands as val_lig
  pdb_fn = 'tst_validate_ligands_4_icode.pdb'
  json_fn = 'tst_validate_ligands_4_icode_ligand_interactions.json'
  res = {}
  try:
    for second in ('   1A', '   2 '):
      with open(pdb_fn, 'w') as fh:
        fh.write('\n'.join(_icode_two_gol('   1 ', second)) + '\nEND\n')
      result = run_program(
        program_class = val_lig.Program,
        args          = [pdb_fn, 'interactions=True'],
        logger        = null_out())
      lrs = list(result.ligand_manager)
      assert len(lrs) == 2, len(lrs)
      for lr in lrs:
        atoms = lr.model.get_hierarchy().atoms()
        heavy = [i for i in lr.ligand_isel
                 if not atoms[i].element_is_hydrogen()]
        assert list(lr.ligand_isel_noH) == heavy, (lr.id_str, lr.sel_str)
        assert list(lr.model.iselection(lr.sel_str)) == list(lr.ligand_isel), \
          (lr.id_str, lr.sel_str)
      res[second] = lrs
  finally:
    for fn in (pdb_fn, json_fn):
      if os.path.isfile(fn):
        os.remove(fn)
  # 1 and 1A: each from its own atoms
  for lr, occ, b, bond_n, missing in zip(res['   1A'],
      (1.0, 0.5), (20.0, 40.0), (5, 4), ([], ['O3'])):
    assert approx_equal(lr.get_occupancies().occ_mean, occ), lr.id_str
    assert approx_equal(lr.get_adps().b_mean, b), lr.id_str
    assert lr.get_adps().n_iso == len(lr.ligand_isel_noH)
    assert lr.get_rmsds().bond_n == bond_n, (lr.id_str, lr.get_rmsds().bond_n)
    assert lr.get_missing_atoms().missing_heavy == missing, lr.id_str
    r = lr.get_interactions()
    assert r['status'] == 'ok', r
    assert '"' not in lr.fn_string, lr.fn_string
  assert res['   1A'][0].fn_string != res['   1A'][1].fn_string
  # the control: the strings are unchanged
  assert [lr.sel_str for lr in res['   2 ']] == [
    'chain A and resseq 1 and resname GOL ',
    'chain A and resseq 2 and resname GOL ']

def run_test45():
  '''
  Two ligands whose insertion codes differ only in case (GOL A 1a and
  GOL A 1A): neither string selects the first alone, resid is matched without
  regard to case. The manager stops; the message names the ligand and gives,
  for each string, the atoms selected, those of them that are not atoms of the
  ligand and the atoms of the ligand that are missed.
  '''
  print('test45')
  msg = _icode_sorry(_icode_two_gol('   1a', '   1A'))
  lines = msg.splitlines()
  assert len(lines) == 4, msg
  assert lines[0] == ('Ligand GOL A 1a: neither of the two selection strings '
    'tried selects exactly its 6 atoms.'), msg
  counts = (' selects 11 atoms: 5 are not atoms of this ligand, 0 atoms of the '
    'ligand are missed.')
  assert lines[1] == '  "chain A and resseq 1 and resname GOL"' + counts, msg
  assert lines[2] == \
    '  "chain A and resseq 1 and resname GOL and resid 1a"' + counts, msg
  assert lines[3] == _icode_last_line, msg

def run_test46():
  '''
  A protein residue and a ligand with the same residue number and no insertion
  code in one chain id, separated by TER: the selection string of the ligand
  has no resid.
  '''
  print('test46')
  vl = _icode_manager([_icode_cryst1] + _icode_ala_lines('A', '   1 ')
    + ['TER'] + _icode_gol_lines('A', '   1 '))
  assert [lr.sel_str for lr in vl] == [_icode_sel_str], \
    [lr.sel_str for lr in vl]

def run_test47():
  '''
  A residue number field that cannot be decoded (' 1AB') in a residue that is
  not a ligand does not stop the search for ligands.
  '''
  print('test47')
  vl = _icode_manager([_icode_cryst1] + _icode_gol_lines('A', '   1 ')
    + _icode_ala_lines('B', ' 1AB '))
  assert [lr.sel_str for lr in vl] == [_icode_sel_str], \
    [lr.sel_str for lr in vl]
  assert len(vl[0].ligand_isel_noH) == 6

def run_test50():
  '''
  A ligand and a residue with another name that differ in the insertion code
  (GOL A 1 and ALA A 1A): the residue name tells them apart, the selection
  string of the ligand has no resid.
  '''
  print('test50')
  vl = _icode_manager([_icode_cryst1] + _icode_gol_lines('A', '   1 ')
    + _icode_ala_lines('A', '   1A'))
  assert [lr.sel_str for lr in vl] == [_icode_sel_str], \
    [lr.sel_str for lr in vl]

def run_test51():
  '''
  An insertion code that the selection syntax does not accept ('(') on a
  ligand that the string without resid selects (ALA A 1 and GOL A 1(): the
  ligand is validated.
  '''
  print('test51')
  vl = _icode_manager([_icode_cryst1] + _icode_ala_lines('A', '   1 ')
    + _icode_gol_lines('A', '   1('))
  assert [lr.sel_str for lr in vl] == [_icode_sel_str], \
    [lr.sel_str for lr in vl]
  assert len(vl[0].ligand_isel_noH) == 6
  assert vl[0].get_rmsds().bond_n == 5

def run_test52():
  '''
  A single ligand that neither string selects (residue number field '0001'):
  the message says that each string selects no atom and misses the six of the
  ligand.
  '''
  print('test52')
  msg = _icode_sorry([_icode_cryst1] + _icode_gol_lines('A', '0001 '))
  lines = msg.splitlines()
  assert len(lines) == 5, msg
  assert lines[0] == ('Ligand GOL A 0001: neither of the two selection strings '
    'tried selects exactly its 6 atoms.'), msg
  assert msg.count(' selects 0 atoms: 0 are not atoms of this ligand, 6 atoms '
    'of the ligand are missed.') == 2, msg
  assert lines[3] == ('The residue number field of the ligand is "0001"; the '
    'selection strings write the number as "1". Writing the number without '
    'leading zeros in the model file avoids this.'), msg
  assert lines[4] == _icode_last_line, msg

def run_test53():
  '''
  Two ligands that differ only in the insertion code, each in conformers A and
  B: four ligands. Each string has resid and the altloc clause, and selects
  exactly the atoms of its ligand.
  '''
  print('test53')
  vl = _icode_manager([_icode_cryst1] + _icode_gol_ab('   1 ')
    + _icode_gol_ab('   1A', dx=15.0))
  assert [lr.sel_str for lr in vl] == [
    'chain A and resseq 1 and resname GOL and resid %s  and (altloc %s or '
    'altloc " ")' % x for x in (('1', 'A'), ('1', 'B'), ('1A', 'A'),
    ('1A', 'B'))], [lr.sel_str for lr in vl]
  for lr in vl:
    assert len(lr.ligand_isel_noH) == 6, (lr.id_str, lr.altloc)
    assert list(lr.model.iselection(lr.sel_str)) == list(lr.ligand_isel), \
      (lr.id_str, lr.altloc)

def run_test54():
  '''
  One ligand in conformers A and B: the strings are as they were, with the
  altloc clause and without resid.
  '''
  print('test54')
  vl = _icode_manager([_icode_cryst1] + _icode_gol_ab('   1 '))
  assert [lr.sel_str for lr in vl] == [
    'chain A and resseq 1 and resname GOL  and (altloc %s or altloc " ")' % x
    for x in 'AB'], [lr.sel_str for lr in vl]

def run_test55():
  '''
  Two ligands that differ only in an insertion code that the selection syntax
  does not accept (GOL A 1 and GOL A 1(): the manager stops at the second; the
  message says that the string with resid is not a valid selection.
  '''
  print('test55')
  msg = _icode_sorry(_icode_two_gol('   1 ', '   1('))
  lines = msg.splitlines()
  assert len(lines) == 4, msg
  assert lines[0] == ('Ligand GOL A 1(: neither of the two selection strings '
    'tried selects exactly its 5 atoms.'), msg
  assert lines[1] == ('  "chain A and resseq 1 and resname GOL" selects 11 '
    'atoms: 6 are not atoms of this ligand, 0 atoms of the ligand are '
    'missed.'), msg
  assert lines[2].startswith('  "chain A and resseq 1 and resname GOL and '
    'resid 1(" is not a valid selection: '), msg
  assert lines[3] == _icode_last_line, msg

# ------------------------------------------------------------------------------

if (__name__ == '__main__'):
  t0 = time.time()
  run()
  print('OK. Time: %8.3f' % (time.time() - t0))
