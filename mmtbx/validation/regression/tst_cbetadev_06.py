from __future__ import absolute_import, division, print_function
import io, json
from math import cos, sin, radians
from libtbx.test_utils import approx_equal
from libtbx.utils import null_out, Sorry
import iotbx.pdb
from mmtbx.validation import cbetadev
from mmtbx.validation import cbd_utils
from mmtbx.validation.regression.tst_cbetadev_05 import get_hierarchy, pdb_str

# per-model strength of the phi/psi correction on the a2.pdb fragment of
# tst_cbetadev_05 (residues 11-16 have corrections)

def run_cbetadev(hierarchy, out=None, quiet=True, **kwds):
  if out is None: out = null_out()
  return cbetadev.cbetadev(hierarchy, out=out, quiet=quiet, **kwds)

def only_strength(c):
  (s,) = c.phi_psi_correction.values()
  return s

def exercise_strength_record():
  c = run_cbetadev(get_hierarchy(), apply_phi_psi_correction=True)
  s = only_strength(c)
  assert s.n == 6 and s.fitted is not None and 0 <= s.applied <= 1
  assert run_cbetadev(get_hierarchy()).phi_psi_correction is None

def exercise_user_strength():
  h = get_hierarchy()
  base = run_cbetadev(h)
  for strength in [0., 0.5, 1.]:
    c = run_cbetadev(h, apply_phi_psi_correction=True,
                     phi_psi_correction_strength=strength)
    s = only_strength(c)
    assert s.user_set and s.applied == strength and not s.check_failed
    if strength == 0.:
      assert [r.deviation for r in c.results] == \
             [r.deviation for r in base.results]

def exercise_strength_scales():
  # the table vector c is v - (corrected at strength 1); at 0.5 the
  # corrected vector must be v - 0.5*c
  h = get_hierarchy()
  kw = dict(apply_phi_psi_correction=True)
  base = run_cbetadev(h)
  full = run_cbetadev(h, phi_psi_correction_strength=1., **kw)
  half = run_cbetadev(h, phi_psi_correction_strength=0.5, **kw)
  def xy(r):
    t = radians(r.dihedral_NABB)
    return r.deviation*cos(t), r.deviation*sin(t)
  n = 0
  for b, f, r in zip(base.results, full.results, half.results):
    assert b.id_str() == f.id_str() == r.id_str()
    (bx, by), (fx, fy) = xy(b), xy(f)
    c = (bx - fx, by - fy)
    if abs(c[0]) + abs(c[1]) < 1e-9:
      assert r.deviation == b.deviation
      continue
    n += 1
    assert approx_equal((r.deviation, r.dihedral_NABB),
      cbd_utils.apply_correction(b.deviation, b.dihedral_NABB, c, 0.5),
      eps=1e-6)
  assert n == 6, n

def exercise_outliers_only_same_strength():
  h = get_hierarchy()
  a = run_cbetadev(h, apply_phi_psi_correction=True)
  b = run_cbetadev(h, apply_phi_psi_correction=True, outliers_only=True)
  assert only_strength(a).fitted == only_strength(b).fitted
  assert only_strength(a).n == only_strength(b).n

def exercise_no_correctable_residues():
  # MLY has no table without use_parent_for_modified_residues
  h = get_hierarchy()
  for ag in h.atom_groups():
    ag.resname = 'MLY'
  out = io.StringIO()
  c = run_cbetadev(h, out=out, quiet=False, apply_phi_psi_correction=True)
  s = only_strength(c)
  assert s.n == 0 and s.fitted is None and s.applied == 0.
  assert 'no residues with a correction' in out.getvalue(), out.getvalue()
  js = json.loads(c.as_JSON())['summary_results']
  (v,) = js.values()
  assert v['phi_psi_correction_fitted_strength'] is None
  assert v['phi_psi_correction_residues'] == 0

def exercise_altlocs():
  # residue 13 with its CB split into A and B, B moved 0.1 A along x
  lines = []
  for line in pdb_str.splitlines():
    if line[12:16] == ' CB ' and line[22:26] == '  13':
      a = line[:16] + 'A' + line[17:54] + '  0.50' + line[60:]
      x = float(line[30:38]) + 0.1
      b = line[:16] + 'B' + line[17:30] + '%8.3f' % x + line[38:54] + \
          '  0.50' + line[60:]
      lines += [a, b]
    else:
      lines.append(line)
  h = iotbx.pdb.input(source_info=None, lines=lines).construct_hierarchy()
  c = run_cbetadev(h, apply_phi_psi_correction=True,
                   phi_psi_correction_strength=0.5)
  s = only_strength(c)
  # generate_protein_threes yields a three per conformer, keyed by the CB's
  # altloc, so conformer B gets its own phi/psi
  assert s.n == 7, s.n
  alts = [r for r in c.results if r.resseq.strip() == '13']
  assert sorted(r.altloc for r in alts) == ['A', 'B'], [r.altloc for r in alts]

def exercise_summary_and_json():
  h = get_hierarchy(n_models=2)
  out = io.StringIO()
  c = run_cbetadev(h, out=out, quiet=False, apply_phi_psi_correction=True,
                   phi_psi_correction_strength=0.5)
  text = out.getvalue()
  assert text.count('(user set)') == 2, text
  assert 'Correction strength model "1" : fitted' in text, text
  assert 'Correction strength model "2" : fitted' in text, text
  js = json.loads(c.as_JSON())['summary_results']
  assert len(js) == 2
  for v in js.values():
    assert v['phi_psi_correction_applied_strength'] == 0.5
    assert v['phi_psi_correction_user_set'] is True
    assert v['phi_psi_correction_check_failed'] is False
    assert v['phi_psi_correction_residues'] == 6
    assert v['phi_psi_correction_fit_residues'] == 6
  # no correction, no fields
  js = json.loads(run_cbetadev(h).as_JSON())['summary_results']
  for v in js.values():
    assert not [k for k in v if k.startswith('phi_psi_correction')]

def ideal_cb_sites(**kwds):
  # {(chain id, resseq): ideal CB site} for the fragment
  c = run_cbetadev(get_hierarchy(), collect_ideal=True, **kwds)
  return dict(((r.chain_id, r.resseq), c.beta_ideal[r.id_str()])
              for r in c.results)

def set_cb_sites(model, sites):
  for chain in model.chains():
    for rg in chain.residue_groups():
      for atom in rg.atoms():
        if atom.name == ' CB ':
          atom.xyz = sites[(chain.id, rg.resseq)]

def exercise_cb_on_ca():
  # a CB on its CA has no dihedral, but does have a deviation
  h = get_hierarchy()
  (rg,) = [rg for rg in h.residue_groups() if rg.resseq == '  13']
  sites = dict((atom.name, atom) for atom in rg.atoms())
  sites[' CB '].xyz = sites[' CA '].xyz
  (r,) = [r for r in run_cbetadev(h).results if r.resseq == '  13']
  assert r.dihedral_NABB == 0. and r.deviation > 1.5, r.deviation
  # nor has one that is off the CA by no more than rounding
  xyz = sites[' CB '].xyz
  sites[' CB '].xyz = (xyz[0] + 1e-9, xyz[1], xyz[2])
  (near,) = [x for x in run_cbetadev(h).results if x.resseq == '  13']
  assert near.dihedral_NABB == 0., near.dihedral_NABB
  sites[' CB '].xyz = xyz
  # with no direction it is neither corrected nor fitted
  c = run_cbetadev(h, apply_phi_psi_correction=True,
                   phi_psi_correction_strength=1.)
  assert [x.deviation for x in c.results if x.resseq == '  13'] == [
    r.deviation]
  s = only_strength(run_cbetadev(h, apply_phi_psi_correction=True))
  sites[' CB '].parent().remove_atom(sites[' CB '])
  without = only_strength(run_cbetadev(h, apply_phi_psi_correction=True))
  assert s.n == without.n == 5, (s.n, without.n)
  assert approx_equal(s.fitted, without.fitted)

def exercise_cb_on_ideal_site():
  # a CB exactly on its ideal site has no deviation direction; its dihedral
  # is 0, so the old output and the correction can use it
  h = get_hierarchy()
  set_cb_sites(h.only_model(), ideal_cb_sites())
  c = run_cbetadev(h)
  assert [r.dihedral_NABB for r in c.results] == [0.]*len(c.results)
  c.show_old_output(out=null_out(), verbose=True)
  c = run_cbetadev(h, apply_phi_psi_correction=True)
  s = only_strength(c)
  assert s.n == 6 and s.check_failed and s.applied == 0., s

def get_two_model_hierarchy():
  # model 1 with each CB on its fully corrected ideal site, so the deviations
  # are the table corrections and correcting helps; model 2 with each CB on
  # its uncorrected ideal site, where any correction raises the deviations
  h = get_hierarchy(n_models=2)
  set_cb_sites(h.models()[0], ideal_cb_sites(apply_phi_psi_correction=True,
                                             phi_psi_correction_strength=1.))
  set_cb_sites(h.models()[1], ideal_cb_sites())
  return h

def exercise_fitted_strength_applied():
  # without a user strength each model gets its own fitted strength, limited
  # to 0..1, and a model the correction would make worse gets none
  h = get_two_model_hierarchy()
  base = run_cbetadev(h)
  full = run_cbetadev(h, apply_phi_psi_correction=True,
                      phi_psi_correction_strength=1.)
  fitted = run_cbetadev(h, apply_phi_psi_correction=True)
  s1 = fitted.phi_psi_correction['   1']
  s2 = fitted.phi_psi_correction['   2']
  assert 0 < s1.applied < 1 and not s1.check_failed, s1
  assert s2.applied == 0. and s2.check_failed, s2
  n = 0
  for b, f, r in zip(base.results, full.results, fitted.results):
    assert b.id_str() == f.id_str() == r.id_str()
    if r.model_id == '   2':
      assert r.deviation == b.deviation
      continue
    tb, tf = radians(b.dihedral_NABB), radians(f.dihedral_NABB)
    c = (b.deviation*cos(tb) - f.deviation*cos(tf),
         b.deviation*sin(tb) - f.deviation*sin(tf))
    if abs(c[0]) + abs(c[1]) < 1e-9: continue
    n += 1
    assert approx_equal((r.deviation, r.dihedral_NABB),
      cbd_utils.apply_correction(b.deviation, b.dihedral_NABB, c, s1.applied),
      eps=1e-6)
  assert n == 6, n

def exercise_two_model_summary():
  h = get_two_model_hierarchy()
  out = io.StringIO()
  c = run_cbetadev(h, out=out, quiet=False, apply_phi_psi_correction=True)
  text = out.getvalue()
  s1 = c.phi_psi_correction['   1']
  assert ('Correction strength model "1" : fitted %.2f, applied %.2f' %
          (s1.fitted, s1.applied)) in text, text
  assert 'Correction not applied model "2"' in text, text
  assert text.count('Correction not applied') == 1, text
  js = json.loads(c.as_JSON())['summary_results']
  assert js['   1']['phi_psi_correction_check_failed'] is False
  assert js['   1']['phi_psi_correction_applied_strength'] == s1.applied
  assert js['   2']['phi_psi_correction_check_failed'] is True
  assert js['   2']['phi_psi_correction_applied_strength'] == 0.

def exercise_gross_deviation_counted():
  # a CB 2.5 A off is corrected but not fitted, and both counts say so
  h = get_hierarchy()
  for atom in h.atoms():
    if atom.name == ' CB ' and atom.parent().parent().resseq == '  13':
      x, y, z = atom.xyz
      atom.xyz = (x + 2.5, y, z)
  out = io.StringIO()
  c = run_cbetadev(h, out=out, quiet=False, apply_phi_psi_correction=True)
  s = only_strength(c)
  assert (s.n, s.n_fit) == (6, 5), (s.n, s.n_fit)
  assert ('(6 residues, 1 with a deviation of 2 Angstrom or more not in the '
          'fit)') in out.getvalue(), out.getvalue()
  (v,) = json.loads(c.as_JSON())['summary_results'].values()
  assert v['phi_psi_correction_residues'] == 6
  assert v['phi_psi_correction_fit_residues'] == 5

def exercise_bad_options():
  # the program relies on the library to refuse these
  h = get_hierarchy()
  for kwds, text in [
      (dict(apply_phi_psi_correction=True, phi_psi_correction_strength=-0.1),
       'between 0 and 1'),
      (dict(apply_phi_psi_correction=True, phi_psi_correction_strength=1.1),
       'between 0 and 1'),
      (dict(phi_psi_correction_strength=0.5),
       'phi_psi_correction_strength requires apply_phi_psi_correction'),
      (dict(phi_psi_correction_region='positive'),
       'phi_psi_correction_region requires apply_phi_psi_correction')]:
    try:
      run_cbetadev(h, **kwds)
    except Sorry as e:
      assert text in str(e), (kwds, str(e))
    else:
      raise AssertionError('Sorry not raised for %s' % kwds)

def exercise_format_summary():
  from libtbx import group_args
  def rec(**kw):
    d = dict(n=412, n_fit=412, fitted=0.31, pulled=0.31, applied=0.31,
             user_set=False,
             check_failed=False, mean_uncorrected=0.061, mean_corrected=0.058)
    d.update(kw)
    return group_args(**d)
  f = cbetadev.format_correction_summary
  assert f('', rec()) == [
    '  Correction strength : fitted 0.31, applied 0.31 (412 residues)']
  assert f(' model "2"', rec(applied=1., user_set=True)) == [
    '  Correction strength model "2" : fitted 0.31, applied 1.00 (user set) '
    '(412 residues)']
  assert f('', rec(n=0, fitted=None, pulled=None, applied=0.)) == [
    '  Correction strength : no residues with a correction']
  assert f('', rec(n_fit=409)) == [
    '  Correction strength : fitted 0.31, applied 0.31 (412 residues, 3 with '
    'a deviation of 2 Angstrom or more not in the fit)']
  assert f('', rec(n_fit=0, fitted=None, pulled=None, applied=0.)) == [
    '  Correction strength : fitted n/a, applied 0.00 (412 residues, 412 '
    'with a deviation of 2 Angstrom or more not in the fit)']
  lines = f('', rec(fitted=-0.42, pulled=-0.3, applied=0.))
  assert lines[1] == ('  WARNING: fitted strength -0.42 is below 0; the C-beta '
    'offsets in this model run against the high-resolution phi/psi pattern')
  lines = f('', rec(applied=0., check_failed=True, mean_corrected=0.065))
  assert lines[-1] == ('  Correction not applied: it would raise the mean '
    'deviation from 0.061 to 0.065 Angstrom')

def exercise_program_option():
  from iotbx.cli_parser import run_program
  from mmtbx.programs import cbetadev as cbetadev_program
  file_name = 'tst_cbetadev_06.pdb'
  with open(file_name, 'w') as f:
    f.write(pdb_str)
  try:
    run_program(program_class=cbetadev_program.Program,
                args=[file_name, 'phi_psi_correction_strength=1'],
                logger=null_out())
  except Sorry as e:
    assert str(e).find(
      'phi_psi_correction_strength requires apply_phi_psi_correction') > -1
  else:
    raise AssertionError('Sorry not raised')
  run_program(program_class=cbetadev_program.Program,
              args=[file_name, 'apply_phi_psi_correction=True',
                    'phi_psi_correction_strength=1'],
              logger=null_out())
  # out of range: a Sorry, not a PHIL traceback
  for strength in ['1.5', '-0.1']:
    try:
      run_program(program_class=cbetadev_program.Program,
                  args=[file_name, 'apply_phi_psi_correction=True',
                        'phi_psi_correction_strength=%s' % strength],
                  logger=null_out())
    except Sorry as e:
      assert str(e) == ('phi_psi_correction_strength must be between 0 and '
                        '1, not %s' % float(strength)), str(e)
    else:
      raise AssertionError('strength %s accepted' % strength)

def run():
  exercise_strength_record()
  exercise_user_strength()
  exercise_strength_scales()
  exercise_outliers_only_same_strength()
  exercise_no_correctable_residues()
  exercise_altlocs()
  exercise_summary_and_json()
  exercise_cb_on_ca()
  exercise_cb_on_ideal_site()
  exercise_fitted_strength_applied()
  exercise_two_model_summary()
  exercise_gross_deviation_counted()
  exercise_bad_options()
  exercise_format_summary()
  exercise_program_option()
  print('OK')

if __name__ == '__main__':
  run()
