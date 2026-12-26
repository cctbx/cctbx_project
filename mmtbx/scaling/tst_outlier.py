from __future__ import absolute_import, division, print_function
from mmtbx import scaling
import math
from cctbx.array_family import flex
from libtbx.test_utils import approx_equal
from six.moves import zip
from six.moves import range


def tst_outliers_compare_mode_mean():
  fobs  = flex.double( range(1000) )/300.0
  fcalc = flex.double( range(1000) )/300.0
  sigmas = None
  epsilon = flex.double( range(1000) )*0 +1.0
  centric = flex.bool( [False]*1000 )

  for ii in range(50):
    a = ii/50.0
    b = 1.0-a*a
    alpha = flex.double( [a]*1000 )
    beta  = flex.double( [b]*1000 )
    tmp_object = scaling.likelihood_ratio_outlier_test(
      fobs,
      sigmas,
      fcalc,
      epsilon,
      centric,
      alpha,
      beta )
    mean = tmp_object.mean_fobs()
    std  = tmp_object.std_fobs()
    mode = tmp_object.posterior_mode()
    sdmo = tmp_object.posterior_mode_snd_der()
    for a,mm,m,v in zip(alpha,mean,mode,sdmo):
      assert  (-1.0/v>0)
      if (a>0.9):
        assert approx_equal(mm,m,eps=1e-1)

  for ii in range(1,50):
    a = ii/50.0
    b = 1.0-a*a
    alpha = flex.double( [a]*1000 )
    beta  = flex.double( [b]*1000 )
    tmp_object = scaling.likelihood_ratio_outlier_test(
      fobs,
      sigmas,
      fcalc,
      epsilon,
      ~centric,
      alpha,
      beta )
    mean = tmp_object.mean_fobs()
    std  = tmp_object.std_fobs()
    mode = tmp_object.posterior_mode()
    sdmo = tmp_object.posterior_mode_snd_der()
    for a,b,fc,mm,m,v in zip(alpha,beta,fcalc,mean,mode,sdmo):
      assert  (-1.0/v>0)
      if (a>0.9):
        if (fc>1.0):
          assert approx_equal(mm,m,eps=1e-1)




def tst_outliers_find_posterior_mode():
  # first check if we can find the posterior mode for the acentric
  # when alpha is close to 1, this should be very close to fcalc
  fobs  =  flex.double( [3]*10 )
  fcalc =  flex.double( range(10) )*10 + 10
  sigmas = flex.double( [0]*10 )
  epsilon = flex.double( [1]*10 )
  centric = flex.bool( [False]*10 )
  beta = flex.double( [1]*10 )
  alpha = flex.double( [0.99]*10 )
  tmp_object = scaling.likelihood_ratio_outlier_test(
     fobs,
     sigmas,
     fcalc,
     epsilon,
     centric,
     alpha,
     beta)
  posterior_mode = tmp_object.posterior_mode()
  for f, m in zip(fcalc,posterior_mode):
    assert approx_equal(f/m, 1, eps=0.05)

  # have a look at centrics
  fobs  =  flex.double( [3]*10 )
  fcalc =  flex.double( range(10) )*100 + 100
  sigmas = flex.double( [0]*10 )
  epsilon = flex.double( [1]*10 )
  centric = flex.bool( [True]*10 )
  beta = flex.double( [1]*10 )
  alpha = flex.double( [0.099]*10 )
  tmp_object = scaling.likelihood_ratio_outlier_test(
     fobs,
     sigmas,
     fcalc,
     epsilon,
     centric,
     alpha,
     beta)
  posterior_mode = tmp_object.posterior_mode()
  for f, m in zip(fcalc,posterior_mode):
    assert approx_equal(m/f, 0.099, eps=0.001)

def tst_loglikelihoods():
  fobs  =  flex.double( range(1000) )/200
  fcalc =  flex.double( [1]*1000 )
  sigmas = flex.double( [0]*1000 )
  epsilon = flex.double( [1]*1000 )
  centric = flex.bool( [False]*1000 )
  beta = flex.double( [1]*1000 )
  alpha = flex.double( [0.99]*1000 )
  tmp_object = scaling.likelihood_ratio_outlier_test(
     fobs,
     sigmas,
     fcalc,
     epsilon,
     centric,
     alpha,
     beta)
  cur_lik = tmp_object.log_likelihood()
  pm_lik  = tmp_object.posterior_mode_log_likelihood()
  mode    = tmp_object.posterior_mode()
  level   = 4.5
  flags   = tmp_object.flag_potential_outliers( 2.0*level )
  for fl,pl,l,m,fo in zip(flags,pm_lik,cur_lik,mode,fobs):
    if pl-l < level*2.0:
      assert fl
    else:
      assert not fl

def tst_posterior_mode_is_maximum():
  # No value of f_obs has a higher log-likelihood than the posterior mode.
  # Acentric: weak reflections with a high alpha, where a search for the
  # mode that stops early shows. Centric: both sides of
  # (alpha*f_calc)**2 = epsilon*beta, below which the mode is 0, and away
  # from alpha*f_obs*f_calc/(epsilon*beta) > 40, where the log-likelihood
  # is approximated with a step.
  fcalc = flex.double()
  alpha = flex.double()
  centric = flex.bool()
  for i in range(11):
    for j in range(11):
      fcalc.append(0.10+0.005*i)
      alpha.append(0.960+0.001*j)
      centric.append(False)
  n_acentric = fcalc.size()
  ratios = [0.5, 0.9, 0.99, 1.01, 1.1, 1.5, 3.0, 10.0]
  for a in [0.3, 0.9, 0.97]:
    for ratio in ratios:
      fcalc.append(ratio*math.sqrt(1.0-a*a)/a)
      alpha.append(a)
      centric.append(True)
  n = fcalc.size()
  beta = 1.0-alpha*alpha
  epsilon = flex.double(n, 1.0)
  tmp_object = scaling.likelihood_ratio_outlier_test(
    flex.double(n, 1.0),
    None,
    fcalc,
    epsilon,
    centric,
    alpha,
    beta)
  mode = tmp_object.posterior_mode()
  at_mode = tmp_object.posterior_mode_log_likelihood()
  for i in range(n_acentric, n):
    if ratios[(i-n_acentric)%len(ratios)] < 1.0:
      assert mode[i] == 0
    else:
      assert mode[i] > 0
  f_max = 2.0*flex.max(alpha*fcalc+flex.sqrt(beta))
  assert flex.max(mode) < f_max/2
  n_steps = 2000
  for step in range(1, n_steps+1):
    at_trial = scaling.likelihood_ratio_outlier_test(
      flex.double(n, f_max*step/n_steps),
      None,
      fcalc,
      epsilon,
      centric,
      alpha,
      beta).log_likelihood()
    assert flex.max(at_trial-at_mode) < 1.e-5

def run():
  tst_outliers_compare_mode_mean()
  tst_outliers_find_posterior_mode()
  tst_loglikelihoods()
  tst_posterior_mode_is_maximum()
  print("OK")

if (__name__ == "__main__"):
  run()
