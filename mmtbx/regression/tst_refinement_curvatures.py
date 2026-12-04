from __future__ import absolute_import, division, print_function
import os
import random
import time
import iotbx.pdb
import mmtbx.model
import mmtbx.f_model
import libtbx.load_env
from cctbx import xray
from cctbx.array_family import flex
from libtbx.test_utils import approx_equal

random.seed(0)
flex.set_random_seed(0)

def get_fmodel(d_min=1.5, noise_fraction=0.05):
  """
  1yjp (P 1 21 1, 66 atoms) with simulated amplitudes: |Fcalc| from direct
  summation plus Gaussian noise of relative size noise_fraction, and the
  amplitude maximum-likelihood target ("ml").
  """
  pdb_file = libtbx.env.find_in_repositories(
    relative_path=os.path.join("iotbx", "regression", "data", "1yjp.pdb"),
    test=os.path.isfile)
  assert pdb_file is not None
  pdb_inp = iotbx.pdb.input(file_name=pdb_file)
  model = mmtbx.model.manager(model_input=pdb_inp)
  xrs = model.get_xray_structure()
  f_calc = xrs.structure_factors(d_min=d_min, algorithm="direct").f_calc()
  f_obs = abs(f_calc)
  sigmas = f_obs.data() * noise_fraction
  noise = flex.random_double(f_obs.data().size(), 1.0) - 0.5
  noise = noise * (12 ** 0.5)  # unit variance
  f_obs = f_obs.customized_copy(
    data=flex.abs(f_obs.data() + sigmas * noise), sigmas=sigmas)
  r_free_flags = f_obs.generate_r_free_flags(fraction=0.1)
  sfg_params = mmtbx.f_model.sf_and_grads_accuracy_master_params.extract()
  sfg_params.algorithm = "direct"
  fmodel = mmtbx.f_model.manager(
    f_obs=f_obs,
    r_free_flags=r_free_flags,
    xray_structure=xrs,
    target_name="ml",
    sf_and_grads_accuracy_params=sfg_params)
  return model, fmodel

def mlf_arguments(fmodel):
  alpha, beta = fmodel.alpha_beta()
  return dict(
    f_obs=fmodel.f_obs().data(),
    r_free_flags=fmodel.r_free_flags().data(),
    alpha=alpha.data(),
    beta=beta.data(),
    scale_factor=fmodel.scale_ml_wrapper(),
    epsilons=fmodel.epsilons,
    centric_flags=fmodel.f_obs().centric_flags().data())

def exact_i1_over_i0(x):
  """I1(x)/I0(x) from the power series, summed in log space."""
  import math
  if x == 0:
    return 0.0
  n_terms = int(2 * x) + 200
  l = math.log(x / 2)
  s0, s1 = 0.0, 0.0
  for k in range(n_terms):
    s0 += math.exp(2 * k * l - 2 * math.lgamma(k + 1) - x)
    s1 += math.exp((2 * k + 1) * l - math.lgamma(k + 1)
                   - math.lgamma(k + 2) - x)
  return s1 / s0

def rice_curvature_at_zero(f_obs, a, sigma, centric):
  """
  d^2 T/d|Fc|^2 at |Fc| = 0 of the Rice (acentric) or folded-normal
  (centric) negative log-likelihood, from I1/I0(0) = 0, (I1/I0)'(0) = 1/2
  and tanh(0) = 0.
  """
  if centric:
    return a * a / sigma - (a * f_obs / sigma) ** 2
  return 2 * a * a / sigma - 2 * (a * f_obs / sigma) ** 2

def mlf_hessian_fd(f_obs, f_calc, alpha, beta, scale_factor, epsilon,
                   centric, h=1.e-5):
  """
  (daa, dbb, dab) of the mlf target of one reflection at f_calc, as central
  finite differences of the gradients of cctbx.xray.mlf_target_and_gradients
  along the real and imaginary axes.
  """
  def gradient(fc):
    return xray.mlf_target_and_gradients(
      f_obs=flex.double([f_obs]), r_free_flags=flex.bool([False]),
      f_calc=flex.complex_double([fc]), alpha=flex.double([alpha]),
      beta=flex.double([beta]), scale_factor=scale_factor,
      epsilons=flex.double([epsilon]), centric_flags=flex.bool([centric]),
      compute_gradients=True).gradients_work()[0]
  d_a = (gradient(f_calc + h) - gradient(f_calc - h)) / (2 * h)
  d_b = (gradient(f_calc + 1j * h) - gradient(f_calc - 1j * h)) / (2 * h)
  assert approx_equal(d_a.imag, d_b.real, eps=1.e-6 * max(1.0, abs(d_a)))
  return (d_a.real, d_b.imag, d_a.imag)

def exercise_mlf_gradients_match_phenix():
  """
  The radial first derivative of mmtbx.refinement.curvatures reproduces
  the gradients of cctbx.xray.mlf_target_and_gradients (to the accuracy of
  the Bessel-ratio polynomial fit in scitbx/math/bessel.h).
  """
  from mmtbx.refinement import curvatures
  model, fmodel = get_fmodel()
  args = mlf_arguments(fmodel)
  f_calc = fmodel.f_model().data()
  k = args["scale_factor"]
  if k <= 0:
    k = 1.0
  a = args["alpha"] * k
  sigma = args["epsilons"] * args["beta"] * (k * k)
  t1, t2 = curvatures.rice_radial_derivatives(
    f_obs=args["f_obs"], f_calc_abs=flex.abs(f_calc), a=a, sigma=sigma,
    centric_flags=args["centric_flags"])
  work = ~args["r_free_flags"]
  g = curvatures.gradients_from_radial(f_calc=f_calc, t1=t1).select(work) \
    * (1.0 / work.count(True))
  g_phenix = xray.mlf_target_and_gradients(
    f_calc=f_calc, compute_gradients=True, **args).gradients_work()
  assert g.size() == g_phenix.size()
  scale = flex.max(flex.abs(g_phenix))
  assert scale > 0
  assert flex.max(flex.abs(g - g_phenix)) / scale < 1.e-6

def exercise_mlf_radial_second_derivative():
  """
  The radial second derivative t2 of rice_radial_derivatives matches a
  central finite difference of the exact radial first derivative (series
  Bessel ratio), for acentric and centric reflections of 1yjp.
  """
  import math
  from mmtbx.refinement import curvatures
  x_values = []
  for noise_fraction in (0.05, 0.5):
    model, fmodel = get_fmodel(noise_fraction=noise_fraction)
    args = mlf_arguments(fmodel)
    f_calc = fmodel.f_model().data()
    fc_abs = flex.abs(f_calc)
    k = args["scale_factor"]
    if k <= 0:
      k = 1.0
    a = args["alpha"] * k
    sigma = args["epsilons"] * args["beta"] * (k * k)
    centric = args["centric_flags"]
    t1, t2 = curvatures.rice_radial_derivatives(
      f_obs=args["f_obs"], f_calc_abs=fc_abs, a=a, sigma=sigma,
      centric_flags=centric)
    def t1_exact(i, fc):
      fo = args["f_obs"][i]
      if centric[i]:
        x = a[i] * fo * fc / sigma[i]
        return a[i] * a[i] * fc / sigma[i] \
             - a[i] * fo / sigma[i] * math.tanh(x)
      x = 2 * a[i] * fo * fc / sigma[i]
      return 2 * a[i] * a[i] * fc / sigma[i] \
           - 2 * a[i] * fo / sigma[i] * exact_i1_over_i0(x)
    # the Bessel argument, weakest and strongest reflections of each kind
    x = 2 * a * args["f_obs"] * fc_abs / sigma
    picked = []
    for flag in (False, True):
      indices = [i for i in range(x.size()) if centric[i] == flag]
      indices.sort(key=lambda i: x[i])
      assert len(indices) > 10
      picked.extend(indices[:5] + indices[-5:])
    for i in picked:
      fc = fc_abs[i]
      h = 1.e-4 * fc
      fd = (t1_exact(i, fc + h) - t1_exact(i, fc - h)) / (2 * h)
      # t1 is a small difference of two large terms; tolerances scale
      # with the larger term, 2 a^2 fc / sigma. t1 uses the Bessel-ratio
      # polynomial fit of scitbx/math/bessel.h, accurate to about 1e-6.
      term = 2 * a[i] * a[i] * fc / sigma[i]
      assert approx_equal(t1[i], t1_exact(i, fc), eps=5.e-6 * term)
      assert approx_equal(t2[i], fd, eps=1.e-5 * term / fc)
      x_values.append(x[i])
  assert max(x_values) > 100  # strong reflections are represented
  assert min(x_values) < 1    # and weak ones

def exercise_mlf_zero_amplitude():
  """
  At |Fc| = 0 the Rice and folded-normal likelihoods are smooth in Fc, with
  gradient zero and the isotropic curvature t2(0) of rice_curvature_at_zero.
  The module returns these limits, which match finite differences of the
  mlf gradients of cctbx.xray across zero, and is continuous there.
  Reflections dropped by mlf.h (alpha <= 0 or beta <= 1e-3) stay zero, and
  hessians_from_radial keeps its zero convention at |Fc| = 0 for a target
  with t1 != 0 there, which has no Hessian at that point.
  """
  import math
  from mmtbx.refinement import curvatures
  # one reflection with a = sigma = 1: the curvature at zero is positive,
  # zero and negative for Fo = 0.5, 1 and 2
  for centric in (False, True):
    for f_obs in (0.5, 1.0, 2.0):
      expected = rice_curvature_at_zero(
        f_obs=f_obs, a=1.0, sigma=1.0, centric=centric)
      t1, t2 = curvatures.rice_radial_derivatives(
        f_obs=flex.double([f_obs]), f_calc_abs=flex.double([0.0]),
        a=flex.double([1.0]), sigma=flex.double([1.0]),
        centric_flags=flex.bool([centric]))
      assert t1[0] == 0
      assert approx_equal(t2[0], expected, eps=1.e-10)
      zero = flex.complex_double([0j])
      assert curvatures.gradients_from_radial(f_calc=zero, t1=t1)[0] == 0
      assert approx_equal(
        curvatures.hessians_from_radial(f_calc=zero, t1=t1, t2=t2)[0],
        (expected, expected, 0), eps=1.e-10)
      fd = mlf_hessian_fd(
        f_obs=f_obs, f_calc=0j, alpha=1.0, beta=1.0, scale_factor=1.0,
        epsilon=1.0, centric=centric)
      assert approx_equal(fd, (expected, expected, 0), eps=1.e-6)
      def hessian(fc):
        return curvatures.mlf_hessians_work(
          f_obs=flex.double([f_obs]), r_free_flags=flex.bool([False]),
          f_calc=flex.complex_double([fc]), alpha=flex.double([1.0]),
          beta=flex.double([1.0]), scale_factor=1.0,
          epsilons=flex.double([1.0]), centric_flags=flex.bool([centric]))[0]
      assert approx_equal(hessian(0j), fd, eps=1.e-6)
      # continuity: approaching zero along the axes and obliquely
      for direction in (1, 1j, -1, (1 + 1j) / math.sqrt(2)):
        assert approx_equal(hessian(1.e-6 * direction), fd, eps=1.e-6)
  # the working-set helper on 1yjp: three reflections of each kind set to
  # zero, one more also dropped through alpha = 0
  model, fmodel = get_fmodel()
  args = mlf_arguments(fmodel)
  reference = curvatures.mlf_hessians_work(
    f_calc=fmodel.f_model().data(), **args)
  work = ~args["r_free_flags"]
  n_work = work.count(True)
  positions = list(work.iselection())
  centric = args["centric_flags"]
  picked = []
  for flag in (False, True):
    indices = []
    for i in positions:
      if centric[i] == flag:
        indices.append(i)
    assert len(indices) > 3
    picked.extend(indices[:3])
  masked = positions[-1]
  assert masked not in picked
  f_calc = fmodel.f_model().data().deep_copy()
  for i in picked + [masked]:
    f_calc[i] = 0j
  alpha = args["alpha"].deep_copy()
  alpha[masked] = 0.0
  args["alpha"] = alpha
  hessians = curvatures.mlf_hessians_work(f_calc=f_calc, **args)
  assert hessians.size() == n_work
  k = args["scale_factor"]
  if k <= 0:
    k = 1.0
  for i in picked:
    a = args["alpha"][i] * k
    sigma = args["epsilons"][i] * args["beta"][i] * (k * k)
    expected = rice_curvature_at_zero(
      f_obs=args["f_obs"][i], a=a, sigma=sigma, centric=centric[i])
    fd = mlf_hessian_fd(
      f_obs=args["f_obs"][i], f_calc=0j, alpha=args["alpha"][i],
      beta=args["beta"][i], scale_factor=args["scale_factor"],
      epsilon=args["epsilons"][i], centric=centric[i])
    tolerance = 1.e-6 * max(1.0, abs(expected))
    assert approx_equal(fd, (expected, expected, 0), eps=tolerance)
    j = positions.index(i)
    assert approx_equal(hessians[j], tuple(v / n_work for v in fd),
      eps=tolerance / n_work)
  assert hessians[positions.index(masked)] == (0, 0, 0)
  changed = flex.bool(n_work, False)
  for i in picked + [masked]:
    changed[positions.index(i)] = True
  assert flex.max(
    (hessians.select(~changed) - reference.select(~changed)).norms()) == 0
  # a target with t1 != 0 at |Fc| = 0 (amplitude least squares with
  # Fo > 0) has no gradient or Hessian there: the zero convention stays
  zero = flex.complex_double([0j])
  t1 = flex.double([-1.0])
  t2 = flex.double([2.0])
  assert curvatures.gradients_from_radial(f_calc=zero, t1=t1)[0] == 0
  assert curvatures.hessians_from_radial(
    f_calc=zero, t1=t1, t2=t2)[0] == (0, 0, 0)

def exercise_least_squares_limit():
  """
  hessians_from_radial reproduces the second derivatives of the amplitude
  least-squares target in cctbx/xray/targets/least_squares.h, with the
  radial derivatives of w (fo - k |Fc|)^2 / sum(w fo^2) as input.
  """
  from mmtbx.refinement import curvatures
  model, fmodel = get_fmodel()
  f_obs = fmodel.f_obs().data()
  f_calc = fmodel.f_model().data()
  weights = flex.double(f_obs.size(), 1.0)
  k = 1.3
  ls = xray.targets_least_squares(
    compute_scale_using_all_data=False,
    obs_type="F",
    obs=f_obs,
    weights=weights,
    r_free_flags=None,
    f_calc=f_calc,
    derivatives_depth=2,
    scale_factor=k)
  fc_abs = flex.abs(f_calc)
  norm = flex.sum(weights * f_obs * f_obs)
  t1 = -2 * weights * k * (f_obs - k * fc_abs) / norm
  t2 = 2 * weights * k * k / norm
  hessians = curvatures.hessians_from_radial(f_calc=f_calc, t1=t1, t2=t2)
  assert approx_equal(ls.gradients_work(),
    curvatures.gradients_from_radial(f_calc=f_calc, t1=t1), eps=1.e-10)
  assert approx_equal(hessians, ls.hessians_work(), eps=1.e-10)

def run():
  exercise_least_squares_limit()
  exercise_mlf_gradients_match_phenix()
  exercise_mlf_radial_second_derivative()
  exercise_mlf_zero_amplitude()
  print("OK")

if __name__ == "__main__":
  t0 = time.time()
  run()
  print("Time: %6.2f" % (time.time() - t0))
