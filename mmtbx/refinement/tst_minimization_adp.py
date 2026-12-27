import math
import random
import time
import iotbx.pdb
import mmtbx
import mmtbx.f_model
import mmtbx.model
import scitbx.lbfgs
from cctbx import adptbx
from cctbx.array_family import flex
from libtbx import group_args
from libtbx.test_utils import approx_equal
from libtbx.utils import null_out
from mmtbx.refinement import adp_refinement, minimization, refinement_flags
from mmtbx.refinement import weights

#-----------------------------------------------------------------------------
# ADP refinement (mmtbx.refinement.minimization, refine_adp=True): the
# parameters of the minimizer are u_iso and the six components of u_cart, so
# the gradient handed to it, data and restraints, must be the derivative of
# the target with respect to these. Checked against finite differences for
# isotropic, anisotropic and mixed models, each without H, with H that are
# not refined (riding) and with H refined individually, in a cell far from
# orthogonal with unequal edges (there derivatives with respect to u_star and
# u_cart differ a lot). Also: the restraint gradient used in the weight
# calculation is the same one, the minimization runs without line search
# errors, and a large shift of a parameter is not cut.
#-----------------------------------------------------------------------------

pdb_str = """\
CRYST1   17.000   21.000   13.000  75.00 100.00 110.00 P 1
ATOM      1  N   ARG A  50       6.642  11.452   6.691  1.00 10.00           N
ATOM      2  CA  ARG A  50       7.570  10.240   6.682  1.00 10.00           C
ATOM      3  C   ARG A  50       9.005  10.280   6.707  1.00 10.00           C
ATOM      4  O   ARG A  50       9.602  11.108   6.810  1.00 10.00           O
ATOM      5  CB  ARG A  50       6.962   9.371   5.075  1.00 10.00           C
ATOM      6  CG  ARG A  50       5.382   9.275   4.806  1.00 10.00           C
ATOM      7  CD  ARG A  50       4.830   7.928   6.084  1.00 10.00           C
ATOM      8  NE  ARG A  50       5.434   6.841   5.374  1.00 10.00           N
ATOM      9  CZ  ARG A  50       6.450   6.116   6.035  1.00 10.00           C
ATOM     10  NH1 ARG A  50       7.392   6.694   6.803  1.00 10.00           N
ATOM     11  NH2 ARG A  50       6.898   5.026   5.305  1.00 10.00           N
ATOM     12  HA  ARG A  50       6.817   9.405   7.203  1.00 10.00           H
ATOM     13  HB2 ARG A  50       7.451   9.961   4.409  1.00 10.00           H
ATOM     14  HB3 ARG A  50       7.391   8.588   5.297  1.00 10.00           H
ATOM     15  HG2 ARG A  50       5.016  10.089   5.174  1.00 10.00           H
ATOM     16  HG3 ARG A  50       5.385   9.031   4.141  1.00 10.00           H
ATOM     17  HD2 ARG A  50       5.268   8.147   6.643  1.00 10.00           H
ATOM     18  HD3 ARG A  50       3.909   8.226   5.899  1.00 10.00           H
ATOM     19  HE  ARG A  50       5.208   6.478   4.962  1.00 10.00           H
ATOM     20 HH11 ARG A  50       6.970   7.301   7.302  1.00 10.00           H
ATOM     21 HH12 ARG A  50       7.866   6.356   7.069  1.00 10.00           H
ATOM     22 HH21 ARG A  50       6.604   4.626   5.005  1.00 10.00           H
ATOM     23 HH22 ARG A  50       7.522   4.396   5.734  1.00 10.00           H
"""

# H atoms: absent, present and not refined, refined individually
h_modes = [None, "riding", "individual"]

iso_restraints = adp_refinement.adp_restraints_master_params.extract().iso

class target_weights(object):
  def __init__(self, wx, w):
    self.adp_weights_result = weights.weights(wx=wx, wx_scale=1, w=w)

def get_parameters(xray_structure):
  """
  Refinable ADP parameters in the order the minimizer packs them: per atom
  u_iso or the six components of u_cart. Each one is (i_seq, k), k=None for
  u_iso.
  """
  result = []
  for i_seq, sc in enumerate(xray_structure.scatterers()):
    if(sc.flags.use_u_iso() and sc.flags.grad_u_iso()):
      result.append((i_seq, None))
    if(sc.flags.use_u_aniso() and sc.flags.grad_u_aniso()):
      result.extend([(i_seq, k) for k in range(6)])
  return result

def shift_parameter(xray_structure, parameter, shift):
  i_seq, k = parameter
  sc = xray_structure.scatterers()[i_seq]
  if(k is None):
    sc.u_iso += shift
  else:
    unit_cell = xray_structure.unit_cell()
    u_cart = list(adptbx.u_star_as_u_cart(unit_cell, sc.u_star))
    u_cart[k] += shift
    sc.u_star = adptbx.u_cart_as_u_star(unit_cell, u_cart)

def finite_differences(target, xray_structure, eps=1.e-5):
  """
  Derivatives of target() with respect to all refinable ADP parameters.
  """
  result = flex.double()
  for parameter in get_parameters(xray_structure):
    values = []
    for sign in [-1, 1]:
      shift_parameter(xray_structure, parameter, sign*eps)
      values.append(target())
      shift_parameter(xray_structure, parameter, -sign*eps)
    result.append((values[1]-values[0])/(2*eps))
  return result

class capture(minimization.lbfgs):
  """
  The minimizer, recording every (f, g) it hands to LBFGS. At the first
  evaluation it can also differentiate the target by finite differences, with
  the target functor the minimizer prepared for the run but without its shift
  and gradient machinery: the ADP of the scatterers changed directly.
  """
  def __init__(self, fd=False, **kw):
    self.do_fd = fd
    self.evaluations = []
    self.fd = None
    minimization.lbfgs.__init__(self, **kw)

  def compute_functional_and_gradients(self):
    f, g = minimization.lbfgs.compute_functional_and_gradients(self)
    if(len(self.evaluations) == 0 and self.do_fd):
      assert approx_equal(self.target(), f, eps=1.e-8*abs(f))
      self.fd = finite_differences(
        target=self.target, xray_structure=self.xray_structure)
      self.target()
    self.evaluations.append((f, g.deep_copy()))
    return f, g

  def target(self):
    self.fmodels.update_xray_structure(
      xray_structure=self.xray_structure, update_f_calc=True)
    result = self.fmodels.target_and_gradients(
      weights=self.weights, compute_gradients=False).target()
    if(self.weights.w > 0):
      result += self.weights.w * self.model.energies_adp(
        iso_restraints=iso_restraints, compute_gradients=False,
        use_hd=(self.h_params.refine == "individual")).target
    return result

def random_u_cart(u_iso):
  """
  Positive definite, clearly anisotropic, with large off-diagonal elements.
  """
  d = [u_iso*random.uniform(0.5, 1.5) for i in range(3)]
  o = [0.3*u_iso*random.uniform(-1, 1) for i in range(3)]
  result = d+o
  assert adptbx.is_positive_definite(result)
  return result

def set_adp(xray_structure, aniso, selection, b_min, b_max):
  unit_cell = xray_structure.unit_cell()
  for i_seq, sc in enumerate(xray_structure.scatterers()):
    if(not selection[i_seq]): continue
    u_iso = adptbx.b_as_u(random.uniform(b_min, b_max))
    if(aniso[i_seq]):
      sc.u_star = adptbx.u_cart_as_u_star(unit_cell, random_u_cart(u_iso))
    else:
      sc.u_iso = u_iso

def get_model_and_fmodels(aniso_selection_string, h, b_start=(8, 25)):
  """
  Non-H atoms of the selection are anisotropic, all other atoms isotropic.
  Data are from one set of ADP, the refined atoms of the model have another.
  Returns also the selections of anisotropic and of refined atoms.
  """
  assert h in h_modes
  random.seed(0)
  flex.set_random_seed(0)
  lines = pdb_str.split("\n")
  if(h is None):
    lines = [l for l in lines if not l.endswith(" H")]
  pdb_inp = iotbx.pdb.input(lines=lines, source_info=None)
  model = mmtbx.model.manager(model_input=pdb_inp, log=null_out())
  model.process(make_restraints=True)
  xrs = model.get_xray_structure()
  hd = model.get_hd_selection()
  assert hd.count(True) == (0 if h is None else 12)
  if(aniso_selection_string is None):
    aniso = flex.bool(xrs.scatterers().size(), False)
  else:
    aniso = model.selection(aniso_selection_string) & ~hd
  refined = flex.bool(xrs.scatterers().size(), True)
  if(h == "riding"):
    refined = ~hd
  xrs.convert_to_anisotropic(selection=aniso)
  assert xrs.use_u_aniso().all_eq(aniso)
  assert xrs.use_u_iso().all_eq(~aniso)
  set_adp(xrs, aniso, selection=flex.bool(refined.size(), True), b_min=8,
    b_max=25)
  f_obs = abs(xrs.structure_factors(d_min=1.5, algorithm="direct").f_calc())
  r_free_flags = f_obs.generate_r_free_flags()
  set_adp(xrs, aniso, selection=refined, b_min=b_start[0], b_max=b_start[1])
  model.set_refinement_flags(refinement_flags.manager(
    individual_adp       = True,
    adp_individual_iso   = ~aniso & refined,
    adp_individual_aniso = aniso))
  model.set_refine_individual_adp()
  sfg = mmtbx.f_model.sf_and_grads_accuracy_master_params.extract()
  sfg.algorithm = "direct"
  # A least-squares target: no prepared state, so the function can be
  # evaluated outside the minimizer exactly as inside it.
  fmodel = mmtbx.f_model.manager(
    f_obs                        = f_obs,
    r_free_flags                 = r_free_flags,
    xray_structure               = model.get_xray_structure(),
    target_name                  = "ls_wunit_k1",
    sf_and_grads_accuracy_params = sfg)
  assert fmodel.xray_structure is model.get_xray_structure()
  fmodel.update_xray_structure(update_f_calc=True, update_f_mask=True)
  n_parameters = (~aniso & refined).count(True) + 6*aniso.count(True)
  return model, mmtbx.fmodels(fmodel_xray=fmodel), refined, n_parameters

def minimize(model, fmodels, h, wx, w, max_iterations, fd=False):
  return capture(
    fd                       = fd,
    fmodels                  = fmodels,
    restraints_manager       = model.get_restraints_manager(),
    model                    = model,
    refine_adp               = True,
    target_weights           = target_weights(wx=wx, w=w),
    iso_restraints           = iso_restraints,
    h_params                 = group_args(refine=h),
    collect_monitor          = False,
    lbfgs_termination_params = scitbx.lbfgs.termination_parameters(
      max_iterations=max_iterations))

def exercise_restraints_gradient(aniso_selection_string, h,
      tolerance=1.e-5):
  """
  model.energies_adp: gradients against finite differences of its target.
  """
  model, fmodels, refined, n_parameters = get_model_and_fmodels(
    aniso_selection_string, h)
  xrs = model.get_xray_structure()
  use_hd = (h == "individual")
  def target():
    return model.energies_adp(iso_restraints=iso_restraints,
      compute_gradients=False, use_hd=use_hd).target
  e = model.energies_adp(iso_restraints=iso_restraints,
    compute_gradients=True, use_hd=use_hd)
  assert e.number_of_restraints > 0
  g = flex.double()
  for i_seq, k in get_parameters(xrs):
    if(k is None): g.append(e.u_iso_gradients[i_seq])
    else:          g.append(e.u_aniso_gradients[i_seq][k])
  fd = finite_differences(target=target, xray_structure=xrs)
  assert g.size() == fd.size() == n_parameters
  assert flex.max(flex.abs(fd)) > 0.01
  scale = flex.max(flex.abs(fd))
  assert flex.max(flex.abs(g-fd)) < tolerance*scale, list(zip(g, fd))
  if(not use_hd):
    # Same gradient in the weight calculation, which is done without H
    # (only the norm of the gradient is used there)
    ag = weights.adp_gradients(fmodel=fmodels.fmodel_xray(), model=model,
      iso_restraints=iso_restraints, shake=0)
    assert ag.gu.size() == ag.gxu.size() == fd.size()
    assert approx_equal(ag.gu.norm(), fd.norm(), eps=tolerance*fd.norm())
  print("  restraints, aniso=%s h=%s: max |g - fd| / max |fd| = %.1e"%(
    aniso_selection_string, h, flex.max(flex.abs(g-fd))/scale))

def exercise_gradient(aniso_selection_string, h, wx, w, tolerance=1.e-4):
  """
  The gradient the minimizer gets against finite differences of its target.
  """
  model, fmodels, refined, n_parameters = get_model_and_fmodels(
    aniso_selection_string, h)
  minimized = minimize(model, fmodels, h=h, wx=wx, w=w, max_iterations=0,
    fd=True)
  g0 = minimized.evaluations[0][1]
  fd = minimized.fd
  assert g0.size() == fd.size() == n_parameters
  scale = flex.max(flex.abs(fd))
  assert scale > 0
  assert flex.max(flex.abs(g0-fd)) < tolerance*scale, list(zip(g0, fd))
  print("  aniso=%s h=%s wx=%s w=%s: max |g - fd| / max |fd| = %.1e"%(
    aniso_selection_string, h, wx, w, flex.max(flex.abs(g0-fd))/scale))

def exercise_minimization(aniso_selection_string, h, max_iterations=25):
  """
  No line search errors, the target goes down a lot, few function
  evaluations per iteration (a line search that fails takes 20).
  """
  model, fmodels, refined, n_parameters = get_model_and_fmodels(
    aniso_selection_string, h)
  r_start = fmodels.fmodel_xray().r_work()
  minimized = minimize(model, fmodels, h=h, wx=1, w=1,
    max_iterations=max_iterations)
  m = minimized.minimizer
  assert m.error is None, m.error
  assert m.iter() >= 5, m.iter()
  assert m.nfun() <= 1.5*m.iter(), (m.iter(), m.nfun())
  f_first = minimized.evaluations[0][0]
  f_last = minimized.evaluations[-1][0]
  assert f_last < 0.2*f_first, (f_first, f_last)
  r_final = fmodels.fmodel_xray().r_work()
  assert r_final < 0.5*r_start, (r_start, r_final)
  print("  aniso=%s h=%s: iterations %d evaluations %d r_work %.4f -> %.4f"%(
    aniso_selection_string, h, m.iter(), m.nfun(), r_start, r_final))

def exercise_large_shifts(aniso_selection_string, h):
  """
  ADP start far above the values the data are from: all refined ones must
  come down by much more than 5 A**2 (shifts used to be cut at -5 A**2).
  """
  model, fmodels, refined, n_parameters = get_model_and_fmodels(
    aniso_selection_string, h, b_start=(55, 65))
  xrs = model.get_xray_structure()
  b_start = xrs.extract_u_iso_or_u_equiv().select(refined)*adptbx.u_as_b(1)
  minimized = minimize(model, fmodels, h=h, wx=1, w=1, max_iterations=50)
  assert minimized.minimizer.error is None, minimized.minimizer.error
  b_final = xrs.extract_u_iso_or_u_equiv().select(refined)*adptbx.u_as_b(1)
  shifts = b_final-b_start
  assert flex.max(shifts) < -20, list(shifts)
  assert flex.max(b_final) < 35, list(b_final)
  assert math.sqrt(flex.mean(flex.pow2(shifts))) > 30
  print("  aniso=%s h=%s: B shifts from %.1f to %.1f"%(aniso_selection_string,
    h, flex.min(shifts), flex.max(shifts)))

def run():
  mixed = "name CA or name CB or name NE or name NH1 or name O"
  # isotropic, anisotropic, mixed; each without H, with H not refined and
  # with H refined
  for aniso in [None, "all", mixed]:
    for h in h_modes:
      exercise_restraints_gradient(aniso, h)
      exercise_gradient(aniso, h, wx=1, w=0)
      exercise_gradient(aniso, h, wx=1, w=1)
      exercise_gradient(aniso, h, wx=1.e-3, w=1) # restraints dominate
      exercise_minimization(aniso, h)
      exercise_large_shifts(aniso, h)

if(__name__ == "__main__"):
  t0 = time.time()
  run()
  print("Time: %6.4f"%(time.time()-t0))
  print("OK")
