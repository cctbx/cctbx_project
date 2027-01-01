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
from libtbx import group_args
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
  run_test44()
  run_test45()
  run_test46()
  run_test47()
  run_test48()
  run_test49()
  run_test50()
  run_test51()
  run_test52()
  run_test53()
  run_test54()
  run_test55()
  run_test56()
  run_test57()
  run_test58()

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
                     altloc=' ', dy=0.0, dz=0.0):
  '''
  A glycerol (its first n_atoms atoms) with the residue number and insertion
  code given (five characters), shifted by dx, dy and dz.
  '''
  return ['HETATM%5d  %-3s%sGOL %s%s   %8.3f%8.3f%8.3f%6.2f%6.2f           %s'
          % (i + 1, name, altloc, chain, resid, x + dx, y + dy, z + dz, occ, b,
             name[0])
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

def _icode_manager(lines, overlap_dist=None):
  '''
  The manager after run() for the model given as lines, with
  alt_conf.overlap_dist if given.
  '''
  model = mmtbx.model.manager(
    model_input=iotbx.pdb.input(lines=lines, source_info=None), log=null_out())
  model.process(make_restraints=True)
  params = vlmod.master_params().extract().validate_ligands
  params.ligand_code = []
  if overlap_dist is not None:
    params.alt_conf.overlap_dist = overlap_dist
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

def _partner_split_gol(chain_b, resid_b):
  '''
  The manager for a glycerol modelled as altloc A in GOL A 1 and as altloc B,
  0.3 A away in x and y, in the chain and residue given (five characters),
  occupancy 0.50 each.
  '''
  vl = _icode_manager([_icode_cryst1]
    + _icode_gol_lines('A', '   1 ', altloc='A', occ=0.5)
    + _icode_gol_lines(chain_b, resid_b, altloc='B', dx=0.3, dy=0.3, occ=0.5))
  assert len(vl) == 2, len(vl)
  return vl

def run_test44():
  '''
  A ligand split over two residues that differ only in the insertion code
  (altloc A in GOL A 1, altloc B in GOL A 1A) is a split residue: each
  conformer names the other as its partner, with the insertion code. A
  partner without the field icode, as in a result saved by an earlier
  version, is written without one.
  '''
  print('test44')
  vl = _partner_split_gol('A', '   1A')
  ac_a, ac_b = [lr.get_alt_conf() for lr in vl]
  for ac, icode, altloc in ((ac_a, 'A', 'B'), (ac_b, '', 'A')):
    assert ac.state == 'split_residue', ac.state
    assert ac.partner.resseq == 1 and ac.partner.icode == icode, \
      (ac.partner.resseq, ac.partner.icode)
    assert ac.partner.altloc.strip() == altloc
    assert approx_equal(ac.occupancy.occ_sum, 1.0)
    assert ac.occupancy.sum_ok
    assert ac.flag == 'inspect', ac.flag
  assert ac_a.reason == 'altloc A; partner modelled as GOL A 1A (altloc B)', \
    ac_a.reason
  assert ac_b.reason == 'altloc B; partner modelled as GOL A 1 (altloc A)', \
    ac_b.reason
  assert vlmod._alt_conf_short(ac_a) == 'split A -> A 1A B', \
    vlmod._alt_conf_short(ac_a)
  assert vlmod._alt_conf_short(ac_b) == 'split B -> A 1 A', \
    vlmod._alt_conf_short(ac_b)
  snaps = [lr.as_picklable_snapshot().alt_conf for lr in vl]
  assert [s.partner.icode for s in snaps] == ['A', ''], \
    [s.partner.icode for s in snaps]
  # the control, altloc B in residue 2: the text is unchanged
  vl = _partner_split_gol('A', '   2 ')
  ac_a, ac_b = [lr.get_alt_conf() for lr in vl]
  assert ac_a.reason == 'altloc A; partner modelled as GOL A 2 (altloc B)', \
    ac_a.reason
  assert ac_b.reason == 'altloc B; partner modelled as GOL A 1 (altloc A)', \
    ac_b.reason
  assert ac_a.partner.icode == '' and ac_b.partner.icode == ''
  assert vlmod._alt_conf_short(ac_a) == 'split A -> A 2 B', \
    vlmod._alt_conf_short(ac_a)
  # a saved partner without the field
  old = group_args(chain='A', resseq=2, altloc='B', resname='GOL',
                   is_ligand=True)
  assert not hasattr(old, 'icode')
  assert vlmod._partner_id_str(old) == 'GOL A 2 (altloc B)', \
    vlmod._partner_id_str(old)
  ac_old = group_args(state='split_residue', altloc='A', partner=old)
  assert vlmod._alt_conf_short(ac_old) == 'split A -> A 2 B', \
    vlmod._alt_conf_short(ac_old)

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

def run_test48():
  '''
  A residue with the ligand's own number can be its partner. GOL A 1A (altloc
  A) and GOL B 1A (altloc B) name each other, with the chain. The water HOH
  B 1 is the partner of GOL A 1. GOL B 1 is the partner of GOL A 1, and not
  the water HOH A 3. The water HOH A 1 after TER is the partner of GOL A 1.
  A residue of another MODEL is not the partner: GOL A 1 (altloc B) or the
  water HOH A 2 (altloc B) in MODEL 2 leave GOL A 1 (altloc A) of MODEL 1 a
  lone altloc.
  '''
  print('test48')
  vl = _icode_manager([_icode_cryst1]
    + _icode_gol_lines('A', '   1A', altloc='A', occ=0.5)
    + _icode_gol_lines('B', '   1A', altloc='B', dx=0.3, dy=0.3, occ=0.5))
  assert len(vl) == 2, len(vl)
  ac_a, ac_b = [lr.get_alt_conf() for lr in vl]
  for ac, chain in ((ac_a, 'B'), (ac_b, 'A')):
    assert ac.state == 'split_residue', ac.state
    assert (ac.partner.chain, ac.partner.resseq, ac.partner.icode) == \
      (chain, 1, 'A'), (ac.partner.chain, ac.partner.resseq, ac.partner.icode)
    assert approx_equal(ac.occupancy.occ_sum, 1.0)
  assert ac_a.reason == 'altloc A; partner modelled as GOL B 1A (altloc B)', \
    ac_a.reason
  assert ac_b.reason == 'altloc B; partner modelled as GOL A 1A (altloc A)', \
    ac_b.reason
  # a water with the ligand's number in chain B
  gol_1 = _icode_gol_lines('A', '   1 ', altloc='A', occ=0.6)
  vl = _icode_manager([_icode_cryst1] + gol_1
    + [_partner_atom_line('O', 'B', 'HOH', '   1 ', (6.300, 9.000, 5.300),
                          0.4, 'O', chain='B')])
  assert len(vl) == 1, len(vl)
  ac = vl[0].get_alt_conf()
  assert ac.state == 'split_residue', ac.state
  assert ac.reason == 'altloc A; partner modelled as HOH B 1 (altloc B)', \
    ac.reason
  assert approx_equal(ac.occupancy.occ_sum, 1.0)
  assert ac.flag == 'ok', ac.flag
  # a ligand with the ligand's number in chain B, and a water in chain A
  vl = _icode_manager([_icode_cryst1] + gol_1
    + _icode_gol_lines('B', '   1 ', altloc='B', dy=1.4, occ=0.4)
    + [_partner_atom_line('O', 'B', 'HOH', '   3 ', (6.482, 6.000, 5.563),
                          0.4, 'O')])
  assert len(vl) == 2, len(vl)
  ac = vl[0].get_alt_conf()
  assert ac.reason == 'altloc A; partner modelled as GOL B 1 (altloc B)', \
    ac.reason
  assert ac.partner.is_ligand is True
  assert ac.flag == 'inspect', ac.flag
  ac = vl[1].get_alt_conf()
  assert ac.reason == 'altloc B; partner modelled as GOL A 1 (altloc A)', \
    ac.reason
  # a water with the ligand's chain id and number, after TER
  vl = _icode_manager([_icode_cryst1] + gol_1 + ['TER']
    + [_partner_atom_line('O', 'B', 'HOH', '   1 ', (6.300, 9.000, 5.300),
                          0.4, 'O')])
  assert len(vl) == 1, len(vl)
  ac = vl[0].get_alt_conf()
  assert ac.state == 'split_residue', ac.state
  assert ac.reason == 'altloc A; partner modelled as HOH A 1 (altloc B)', \
    ac.reason
  assert approx_equal(ac.occupancy.occ_sum, 1.0)
  assert ac.flag == 'ok', ac.flag
  # the other conformer, or a water, in another MODEL
  for lines, n_ligands in (
      (_icode_gol_lines('A', '   1 ', altloc='B', dx=0.3, dy=0.3, occ=0.4), 2),
      ([_partner_atom_line('O', 'B', 'HOH', '   2 ', (6.300, 9.000, 5.300),
                           0.4, 'O')], 1)):
    vl = _icode_manager([_icode_cryst1, 'MODEL        1'] + gol_1
      + ['ENDMDL', 'MODEL        2'] + lines + ['ENDMDL'])
    assert len(vl) == n_ligands, len(vl)
    for lr in vl:
      ac = lr.get_alt_conf()
      assert ac.state == 'lone_altloc', ac.reason
      assert ac.partner is None
      assert ac.flag == 'inspect', ac.flag

def run_test49():
  '''
  Display order with insertion codes. The split pair GOL A 1 (altloc A) and
  GOL A 1A (altloc B) has an unrelated ligand between them in the file, and a
  distant GOL A 1B with altloc B follows: the partner 1A is moved next to
  residue 1; 1B is not taken for it. A water partner HOH A 1A (altloc B)
  moves no row: a distant GOL A 1A (altloc B) stays where it is.
  '''
  print('test49')
  vl = _icode_manager([_icode_cryst1]
    + _icode_gol_lines('A', '   1 ', altloc='A', occ=0.5)
    + _icode_gol_lines('A', '   5 ', dx=15.0)
    + _icode_gol_lines('A', '   1A', altloc='B', dx=0.3, dy=0.3, occ=0.5)
    + _icode_gol_lines('A', '   1B', altloc='B', dy=15.0, occ=0.5))
  assert len(vl) == 4, len(vl)
  states = [lr.get_alt_conf().state for lr in vl]
  assert states == ['split_residue', 'single', 'split_residue',
                    'lone_altloc'], states
  order = [id(lr) for lr in vl._ordered_for_display()]
  assert order == [id(vl[i]) for i in (0, 2, 1, 3)], \
    [[id(lr) for lr in vl].index(i) for i in order]
  vl = _icode_manager([_icode_cryst1]
    + _icode_gol_lines('A', '   1 ', altloc='A', occ=0.5)
    + [_partner_atom_line('O', 'B', 'HOH', '   1A', (6.300, 9.000, 5.300),
                          0.5, 'O')]
    + _icode_gol_lines('A', '   5 ', dx=15.0)
    + ['TER']
    + _icode_gol_lines('A', '   1A', altloc='B', dy=15.0, occ=0.5))
  assert len(vl) == 3, len(vl)
  acs = [lr.get_alt_conf() for lr in vl]
  states = [ac.state for ac in acs]
  assert states == ['split_residue', 'single', 'lone_altloc'], states
  assert acs[0].reason == 'altloc A; partner modelled as HOH A 1A (altloc B)', \
    acs[0].reason
  order = [id(lr) for lr in vl._ordered_for_display()]
  assert order == [id(lr) for lr in vl], \
    [[id(lr) for lr in vl].index(i) for i in order]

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

def _partner_atom_line(name, altloc, resname, resid, xyz, occ, element,
                       chain='A'):
  '''
  One atom with the residue number and insertion code given (five
  characters).
  '''
  return ('HETATM   90  %-3s%s%s %s%s   %8.3f%8.3f%8.3f%6.2f 20.00           %s'
          % ((name, altloc, resname, chain, resid) + tuple(xyz)
             + (occ, element)))

def run_test56():
  '''
  The partner of a split residue does not depend on the file order. GOL A 1
  (altloc A, 0.60) has two eligible partners in altloc B: GOL A 2, 1.4 A
  along y, and the water HOH A 3 near O1. The ligand is the partner, and the
  split is flagged, whichever of the two comes first in the file, and also
  when the water is the nearer of the two. Of two waters the nearer is the
  partner, also when it has the higher residue number, and when it is the
  nearer only through a symmetry operator (P 1 2 1, 0.4 A through the
  two-fold axis against 1.8 A in the model as written). Of a water and an
  ion at the same distance, with the same chain id, number and altloc, the
  same one is the partner in both file orders; of two waters at the same
  distance that differ in the insertion code, the one without; of two at the
  same place whose numbers are written '   2' and '0002', the first. A water
  outside alt_conf.overlap_dist is no partner, also when the cutoff has many
  digits. H atoms do not enter the distance, those of a water or those of the
  ligand. A water at partial occupancy near a two-fold axis is measured where
  the model has it, not on the axis: for the ranking (P 2 3) and for the
  cutoff (P 1 2 1).
  '''
  print('test56')
  gol_1 = _icode_gol_lines('A', '   1 ', altloc='A', occ=0.6)
  gol_2 = _icode_gol_lines('A', '   2 ', altloc='B', dy=1.4, occ=0.4)
  hoh_3 = [_partner_atom_line('O', 'B', 'HOH', '   3 ', (6.482, 6.000, 5.563),
                              0.4, 'O')]
  reasons = []
  for lines in (gol_1 + gol_2 + hoh_3, gol_1 + hoh_3 + gol_2,
                hoh_3 + gol_2 + gol_1):
    vl = _icode_manager([_icode_cryst1] + lines)
    assert len(vl) == 2, len(vl)
    ac_1 = find_lr(vl, 'chain A and resseq 1').get_alt_conf()
    ac_2 = find_lr(vl, 'chain A and resseq 2').get_alt_conf()
    assert ac_1.state == 'split_residue', ac_1.state
    assert (ac_1.partner.resname, ac_1.partner.chain, ac_1.partner.resseq,
      ac_1.partner.altloc) == ('GOL', 'A', 2, 'B'), ac_1.reason
    assert ac_1.partner.is_ligand is True
    assert approx_equal(ac_1.occupancy.occ_sum, 1.0)
    assert ac_1.flag == 'inspect', ac_1.flag
    assert ac_2.state == 'split_residue', ac_2.state
    assert (ac_2.partner.resname, ac_2.partner.chain, ac_2.partner.resseq,
      ac_2.partner.altloc) == ('GOL', 'A', 1, 'A'), ac_2.reason
    reasons.append((ac_1.reason, ac_2.reason))
  assert reasons[0] == reasons[1] == reasons[2], reasons
  assert reasons[0] == ('altloc A; partner modelled as GOL A 2 (altloc B)',
    'altloc B; partner modelled as GOL A 1 (altloc A)'), reasons[0]
  # the water 0.50 A from O1, GOL A 2 0.62 A from the ligand
  vl = _icode_manager([_icode_cryst1] + gol_1 + gol_2
    + [_partner_atom_line('O', 'B', 'HOH', '   3 ', (6.482, 7.294, 5.563),
                          0.4, 'O')])
  ac_1 = find_lr(vl, 'chain A and resseq 1').get_alt_conf()
  assert ac_1.reason == 'altloc A; partner modelled as GOL A 2 (altloc B)', \
    ac_1.reason
  assert ac_1.partner.is_ligand is True
  assert ac_1.flag == 'inspect', ac_1.flag
  # two waters, 1.79 A and 0.50 A from O1: the nearer has the higher number.
  # Then P 1 2 1: HOH A 3 is 0.40 A from O1 through -x,y,-z only.
  hoh_2 = [_partner_atom_line('O', 'B', 'HOH', '   2 ', (6.482, 6.000, 5.563),
                              0.2, 'O')]
  for cryst1, xyz in ((_icode_cryst1, (6.482, 7.294, 5.563)),
                      (_icode_cryst1 + ' 2 1', (33.518, 7.394, 34.437))):
    hoh_3 = [_partner_atom_line('O', 'B', 'HOH', '   3 ', xyz, 0.4, 'O')]
    for lines in (gol_1 + hoh_2 + hoh_3, gol_1 + hoh_3 + hoh_2):
      vl = _icode_manager([cryst1] + lines)
      assert len(vl) == 1, len(vl)
      ac = vl[0].get_alt_conf()
      assert ac.reason == 'altloc A; partner modelled as HOH A 3 (altloc B)', \
        (cryst1, ac.reason)
      assert approx_equal(ac.occupancy.occ_sum, 1.0), ac.occupancy.occ_sum
      assert ac.flag == 'ok', ac.flag
  # overlap_dist 1.2345678: HOH A 2 is 1.2345692 A from O1 (%g writes 1.23457),
  # HOH A 3 0.50 A
  hoh_2 = [_partner_atom_line('O', 'B', 'HOH', '   2 ', (6.488, 6.560, 5.600),
                              0.4, 'O')]
  hoh_3 = [_partner_atom_line('O', 'B', 'HOH', '   3 ', (6.482, 7.294, 5.563),
                              0.2, 'O')]
  vl = _icode_manager([_icode_cryst1] + gol_1 + hoh_2, overlap_dist=1.2345678)
  assert len(vl) == 1, len(vl)
  ac = vl[0].get_alt_conf()
  assert (ac.state, ac.partner) == ('lone_altloc', None), ac.reason
  for lines in (gol_1 + hoh_2 + hoh_3, gol_1 + hoh_3 + hoh_2):
    vl = _icode_manager([_icode_cryst1] + lines, overlap_dist=1.2345678)
    assert len(vl) == 1, len(vl)
    ac = vl[0].get_alt_conf()
    assert ac.reason == ('altloc A; partner modelled as HOH A 3 (altloc B); '
      'occupancies sum to 0.80'), ac.reason
  # P 1 2 1, two-fold axis through x = z = 20; HOH A 2 (0.40) is 0.2 A from it.
  # 2.006 A from O1 (1.996 A from the point on the axis): no partner. 1.959 A
  # from O1 (2.059 A from the point on the axis): the partner.
  hoh_2 = [_partner_atom_line('O', 'B', 'HOH', '   2 ', (20.200, 8.800, 20.000),
                              0.4, 'O')]
  for dx, dz, state, reason in (
      (13.518, 12.842, 'lone_altloc', 'lone altloc A (no partner conformation '
       'found); occupancies sum to 0.60'),
      (14.618, 15.697, 'split_residue', 'altloc A; partner modelled as HOH A '
       '2 (altloc B)')):
    vl = _icode_manager([_icode_cryst1 + ' 2 1'] + _icode_gol_lines('A',
      '   1 ', altloc='A', occ=0.6, dx=dx, dy=2.206, dz=dz) + hoh_2)
    assert len(vl) == 1, len(vl)
    ac = vl[0].get_alt_conf()
    assert (ac.state, ac.reason) == (state, reason), (ac.state, ac.reason)
  # HOH B 1 and K B 1, both 2**0.5 A from O1 at (10, 10, 5.563). Whether the
  # two distances are equal as floating point numbers depends on the platform.
  cryst1 = _icode_cryst1.replace('40.000', '32.000')
  gol_1 = _icode_gol_lines('A', '   1 ', altloc='A', dx=3.518, dy=2.206,
                           occ=0.6)
  hoh = [_partner_atom_line('O', 'B', 'HOH', '   1 ', (9, 9, 5.563), 0.4, 'O',
                            chain='B')]
  k = [_partner_atom_line('K', 'B', '  K', '   1 ', (11, 9, 5.563), 0.2, 'K',
                          chain='B')]
  # HOH B 1 and HOH B 1A at the same two places: the coordinates, the last
  # key, would choose HOH B 1A
  hoh_1 = [_partner_atom_line('O', 'B', 'HOH', '   1 ', (11, 9, 5.563), 0.4,
                              'O', chain='B')]
  hoh_1a = [_partner_atom_line('O', 'B', 'HOH', '   1A', (9, 9, 5.563), 0.2,
                               'O', chain='B')]
  for first, ter, second, expected in (
      (hoh, ['TER'], k, ('altloc A; partner modelled as K B 1 (altloc B); '
                         'occupancies sum to 0.80', 0.8, 'inspect')),
      (hoh_1, [], hoh_1a, ('altloc A; partner modelled as HOH B 1 (altloc B)',
                           1.0, 'ok'))):
    results = []
    tie = True
    for lines in (gol_1 + first + ter + second, gol_1 + second + ter + first):
      vl = _icode_manager([cryst1] + lines)
      assert len(vl) == 1, len(vl)
      xyz = [a.xyz for a in vl[0].model.get_hierarchy().atoms()]
      d = [sum((u - v)**2 for u, v in zip(xyz[i], xyz[3])) for i in (6, 7)]
      tie = tie and d[0] == d[1]
      ac = vl[0].get_alt_conf()
      results.append((ac.reason, round(ac.occupancy.occ_sum, 6), ac.flag))
    assert results[0] == results[1], results
    if tie:
      assert results[0] == expected, results[0]
  # O1 at (30.589, 17.210, 37.499). HOH A 2 has its O 1.8 A and an H 0.84 A
  # from O1, HOH A 3 its O 1.2 A. Then the H on O1, 0.84 A from the O of HOH
  # A 2, and no H on the water.
  gol_1 = _icode_gol_lines('A', '   1 ', altloc='A', occ=0.6, dx=24.107,
                           dy=9.416, dz=31.936)
  hoh_2 = [_partner_atom_line('O', 'B', 'HOH', '   2 ',
                              (32.389, 17.210, 37.499), 0.4, 'O')]
  hoh_3 = [_partner_atom_line('O', 'B', 'HOH', '   3 ',
                              (30.589, 16.010, 37.499), 0.2, 'O')]
  for lines in (
      gol_1 + hoh_2 + [_partner_atom_line('H1', 'B', 'HOH', '   2 ',
        (31.429, 17.210, 37.499), 0.4, 'H')] + hoh_3,
      gol_1 + [_partner_atom_line('HO1', 'A', 'GOL', '   1 ',
        (31.549, 17.210, 37.499), 0.6, 'H')] + hoh_2 + hoh_3):
    vl = _icode_manager([_icode_cryst1] + lines)
    assert len(vl) == 1, len(vl)
    ac = vl[0].get_alt_conf()
    assert ac.reason == ('altloc A; partner modelled as HOH A 3 (altloc B); '
      'occupancies sum to 0.80'), ac.reason
  # P 1 2 1, 32 A, two-fold axis through x = z = 16. O1 at (17.996, 10, 16).
  # HOH A 3 is 2.000 A from O1; HOH A 2, 0.2 A from the axis, 2.006 A (1.996 A
  # from the point on the axis), is no partner. Whether a distance equal to
  # the cutoff is inside depends on the platform.
  gol_32 = _icode_gol_lines('A', '   1 ', altloc='A', occ=0.6, dx=11.514,
                            dy=2.206, dz=10.437)
  hoh_2 = [_partner_atom_line('O', 'B', 'HOH', '   2 ', (16.000, 10.000, 16.200),
                              0.4, 'O')]
  hoh_3 = [_partner_atom_line('O', 'B', 'HOH', '   3 ',
                              (19.996, 10.000, 16.000), 0.2, 'O')]
  results = []
  for lines in (gol_32 + hoh_2 + hoh_3, gol_32 + hoh_3 + hoh_2):
    vl = _icode_manager([cryst1 + ' 2 1'] + lines)
    assert len(vl) == 1, len(vl)
    ac = vl[0].get_alt_conf()
    results.append((ac.reason, ac.flag))
  assert results[0] == results[1], results
  if results[0][0].count('partner modelled'):
    assert results[0] == ('altloc A; partner modelled as HOH A 3 (altloc B); '
      'occupancies sum to 0.80', 'inspect'), results[0]
  # two waters at the same place, numbers written '   2' and '0002'
  gol_32 = _icode_gol_lines('A', '   1 ', altloc='A', occ=0.6, dx=3.518,
                            dy=2.206, dz=0.437)
  hoh_2 = [_partner_atom_line('O', 'B', 'HOH', '   2 ', (11, 9, 6), 0.4, 'O',
                              chain='B')]
  hoh_0002 = [_partner_atom_line('O', 'B', 'HOH', '0002 ', (11, 9, 6), 0.2,
                                 'O', chain='B')]
  for lines in (gol_32 + hoh_2 + hoh_0002, gol_32 + hoh_0002 + hoh_2):
    vl = _icode_manager([cryst1] + lines)
    assert len(vl) == 1, len(vl)
    ac = vl[0].get_alt_conf()
    assert ac.reason == 'altloc A; partner modelled as HOH B 2 (altloc B)', \
      ac.reason
    assert approx_equal(ac.partner.occ, 0.4), ac.partner.occ
    assert ac.flag == 'ok', ac.flag
  # P 2 3: HOH A 3 is 0.25 A from the two-fold axis at x = -1/2, y = 1, and
  # 0.975 A from the ligand; from the point on the axis it would be 1.152 A.
  # HOH A 2 is 1.081 A from the ligand.
  hoh_2 = [_partner_atom_line('O', 'B', 'HOH', '   2 ',
                              (-19.754, -39.162, 29.983), 0.2, 'O')]
  hoh_3 = [_partner_atom_line('O', 'B', 'HOH', '   3 ',
                              (-19.779, 40.113, -28.288), 0.4, 'O')]
  for lines in (gol_1 + hoh_2 + hoh_3, gol_1 + hoh_3 + hoh_2):
    vl = _icode_manager([_icode_cryst1.replace('P 1', 'P 2 3')] + lines)
    assert len(vl) == 1, len(vl)
    ac = vl[0].get_alt_conf()
    assert ac.reason == 'altloc A; partner modelled as HOH A 3 (altloc B)', \
      ac.reason
    assert approx_equal(ac.occupancy.occ_sum, 1.0), ac.occupancy.occ_sum
    assert ac.flag == 'ok', ac.flag

def run_test57():
  '''
  The occupancy of the partner is that of its atoms other than H and D. GOL
  A 1 (altloc A, 0.60) with the water HOH A 2 in altloc B, O at 0.70: the sum
  is 1.30 and flagged, with two H at 0.25 on the water, without them, and
  with two D. A sum at the tolerance (0.98, 1.02) is not flagged, for a
  partner and for two conformers in one residue; 1.03 is.
  '''
  print('test57')
  gol_1 = _icode_gol_lines('A', '   1 ', altloc='A', occ=0.6)
  results = []
  for element in ('H', None, 'D'):
    hoh_2 = [_partner_atom_line('O', 'B', 'HOH', '   2 ',
                                (6.300, 9.000, 5.300), 0.7, 'O')]
    if element is not None:
      hoh_2 += [
        _partner_atom_line(element + '1', 'B', 'HOH', '   2 ',
                           (6.420, 9.960, 5.300), 0.25, element),
        _partner_atom_line(element + '2', 'B', 'HOH', '   2 ',
                           (5.340, 8.850, 5.300), 0.25, element)]
    vl = _icode_manager([_icode_cryst1] + gol_1 + hoh_2)
    assert len(vl) == 1, len(vl)
    ac = vl[0].get_alt_conf()
    assert ac.state == 'split_residue', ac.state
    assert ac.partner.resname == 'HOH' and ac.partner.is_ligand is False
    assert approx_equal(ac.partner.occ, 0.7), ac.partner.occ
    assert approx_equal(ac.occupancy.partner_occ, 0.7)
    assert approx_equal(ac.occupancy.occ_sum, 1.3), ac.occupancy.occ_sum
    assert ac.occupancy.sum_ok is False
    assert ac.flag == 'inspect', ac.flag
    results.append(ac.reason)
  assert results[0] == results[1] == results[2], results
  assert results[0] == ('altloc A; partner modelled as HOH A 2 (altloc B); '
    'occupancies sum to 1.30'), results[0]
  for occ, occ_h, ok in ((0.32, None, True), (0.32, 0.7, True),
                         (0.33, None, False), (0.28, None, True)):
    hoh_2 = [_partner_atom_line('O', 'B', 'HOH', '   2 ',
                                (6.300, 9.000, 5.300), 0.7, 'O')]
    if occ_h is not None:
      hoh_2 += [
        _partner_atom_line('H1', 'B', 'HOH', '   2 ', (6.420, 9.960, 5.300),
                           occ_h, 'H'),
        _partner_atom_line('H2', 'B', 'HOH', '   2 ', (5.340, 8.850, 5.300),
                           occ_h, 'H')]
    vl = _icode_manager([_icode_cryst1]
      + _icode_gol_lines('A', '   1 ', altloc='A', occ=occ) + hoh_2)
    ac = vl[0].get_alt_conf()
    assert approx_equal(ac.occupancy.occ_sum, occ + 0.7), ac.occupancy.occ_sum
    assert ac.occupancy.sum_ok is ok, (occ, occ_h, ac.occupancy.occ_sum)
    assert ac.flag == ('ok' if ok else 'inspect'), (occ, occ_h, ac.flag)
  for occ_a, occ_b, ok in ((0.49, 0.49, True), (0.60, 0.42, True),
                           (0.52, 0.51, False), (0.60, 0.38, True)):
    vl = _icode_manager([_icode_cryst1]
      + _icode_gol_lines('A', '   1 ', altloc='A', occ=occ_a)
      + _icode_gol_lines('A', '   1 ', altloc='B', dx=0.3, occ=occ_b))
    assert len(vl) == 2, len(vl)
    for lr in vl:
      ac = lr.get_alt_conf()
      assert ac.state == 'alt_conf', ac.state
      assert ac.occupancy.sum_ok is ok, (occ_a, occ_b, ac.occupancy.occ_sum)
      assert ac.flag == ('ok' if ok else 'inspect'), (occ_a, occ_b, ac.flag)

def run_test58():
  '''
  An altloc on a hydrogen atom alone starts no partner search. GOL A 1 with
  its six non-H atoms without altloc, and the water HOH A 2 in altloc A next
  to it: a single conformation without partner, with H11 in altloc A and
  without it. The same with H11 in altlocs A and B, as reduce2 writes the H
  next to a split neighbour. An H with another residue name in altloc C does
  not make the conformers A and B different chemical entities. A water with
  O in altloc B and H1 in altloc C is a partner.
  '''
  print('test58')
  gol_1 = _icode_gol_lines('A', '   1 ', occ=0.6)
  h11 = [_partner_atom_line('H11', 'A', 'GOL', '   1 ', (6.120, 9.210, 4.030),
                            0.6, 'H')]
  hoh_2 = [_partner_atom_line('O', 'A', 'HOH', '   2 ', (6.300, 9.000, 5.300),
                              0.4, 'O')]
  h11_b = [_partner_atom_line('H11', 'B', 'GOL', '   1 ',
                              (7.560, 9.150, 4.490), 0.6, 'H')]
  reasons = []
  for lines in (gol_1 + h11 + hoh_2, gol_1 + hoh_2, gol_1 + h11 + h11_b):
    vl = _icode_manager([_icode_cryst1] + lines)
    assert len(vl) == 1, len(vl)
    ac = vl[0].get_alt_conf()
    assert ac.state == 'single', ac.state
    assert ac.partner is None
    assert ac.altlocs == [], ac.altlocs
    assert ac.flag == 'ok', ac.flag
    reasons.append(ac.reason)
  assert reasons == ['single conformation'] * 3, reasons
  vl = _icode_manager([_icode_cryst1]
    + _icode_gol_lines('A', '   1 ', altloc='A', occ=0.6)
    + _icode_gol_lines('A', '   1 ', altloc='B', dx=0.3, occ=0.4)
    + [_partner_atom_line('H1', 'C', 'HOH', '   1 ', (8.000, 8.000, 4.000),
                          0.4, 'H')])
  assert len(vl) == 2, len(vl)
  for lr in vl:
    ac = lr.get_alt_conf()
    assert ac.state == 'alt_conf', ac.state
    assert ac.altlocs == ['A', 'B'], ac.altlocs
    assert ac.resnames == ['GOL'], ac.resnames
    assert ac.hetero is False
    assert ac.reason == 'alt confs A/B', ac.reason
    assert ac.flag == 'ok', ac.flag
  vl = _icode_manager([_icode_cryst1]
    + _icode_gol_lines('A', '   1 ', altloc='A', occ=0.6)
    + [_partner_atom_line('O', 'B', 'HOH', '   2 ', (6.300, 9.000, 5.300),
                          0.4, 'O'),
       _partner_atom_line('H1', 'C', 'HOH', '   2 ', (6.420, 9.960, 5.300),
                          0.4, 'H')])
  assert len(vl) == 1, len(vl)
  ac = vl[0].get_alt_conf()
  assert ac.reason == 'altloc A; partner modelled as HOH A 2 (altloc B)', \
    ac.reason
  assert approx_equal(ac.occupancy.occ_sum, 1.0), ac.occupancy.occ_sum
  assert ac.flag == 'ok', ac.flag

# ------------------------------------------------------------------------------

if (__name__ == '__main__'):
  t0 = time.time()
  run()
  print('OK. Time: %8.3f' % (time.time() - t0))
