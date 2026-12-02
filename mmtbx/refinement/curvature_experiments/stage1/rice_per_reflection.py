# Per-reflection curvature kinds of the Rice (acentric) and folded-normal
# (centric) amplitude likelihood, as a function of the signal strength
# zeta = a fc / sqrt(sigma). Units: sigma = 1, a = 1, fc = zeta.
#
# T(fc) = -log p(fo | fc). Reported, in units of the Gauss-Newton value
# (2 a^2/sigma acentric, a^2/sigma centric):
#   obs_rad   observed radial curvature T'' at fo = E[fo]
#   E[T'']    expected radial curvature (Fisher information along |Fc|)
#   E[T'^2]   squared-score expectation (must equal E[T''], identity check)
#   E[T'/fc]  expected tangential curvature (phase direction)
#   iso       isotropic average over the complex plane, (E[T''] + E[T'/fc])/2
#   neg       probability that the observed T'' is negative
#   randy     Randy Read's constant: a^2/(2 sigma) acentric, a^2/sigma centric
# Run with build/bin/libtbx.python (needs numpy and scipy from conda_base).
import numpy as np
from scipy.special import i0e, i1e
from scipy.integrate import quad

def m(x):
  return i1e(x) / i0e(x)

def m_prime(x):
  x = np.asarray(x, dtype=float)
  mm = m(x)
  with np.errstate(divide="ignore", invalid="ignore"):
    r = np.where(x > 0, 1 - mm / np.where(x > 0, x, 1) - mm * mm, 0.5)
  # asymptotic form for large x (identity cancels)
  big = x > 25
  u = 1 / np.where(big, x, 1)
  asym = u**2 * (1/2. + u*(1/4. + u*(3/8. + u*(25/32. + u*(65/32. + u*(3219/512. + u*721/32.))))))
  return np.where(big, asym, r)

def acentric(zeta):
  a, sigma, fc = 1.0, 1.0, zeta
  mu = a * fc
  def pdf(fo):
    return 2 * fo / sigma * np.exp(-(fo - mu)**2 / sigma) * i0e(2 * fo * mu / sigma)
  def t1(fo):
    x = 2 * a * fo * fc / sigma
    return 2 * a * a * fc / sigma - 2 * a * fo / sigma * m(x)
  def t2(fo):
    x = 2 * a * fo * fc / sigma
    return 2 * a * a / sigma - (2 * a * fo / sigma)**2 * m_prime(x)
  hi = mu + 12 * np.sqrt(sigma)
  norm = quad(pdf, 0, hi)[0]
  e = lambda f: quad(lambda fo: f(fo) * pdf(fo), 0, hi, limit=200)[0] / norm
  e_fo = e(lambda fo: fo)
  gn = 2 * a * a / sigma
  return dict(
    obs_rad=t2(e_fo) / gn,
    e_t2=e(t2) / gn,
    e_t1sq=e(lambda fo: t1(fo)**2) / gn,
    e_tan=e(lambda fo: t1(fo) / fc) / gn,
    neg=e(lambda fo: 1.0 * (t2(fo) < 0)),
    randy=(a * a / (2 * sigma)) / gn)

def centric(zeta):
  a, sigma, fc = 1.0, 1.0, zeta
  mu = a * fc
  def pdf(fo):
    x = fo * mu / sigma
    return np.sqrt(2 / (np.pi * sigma)) * np.exp(x - (fo**2 + mu**2) / (2 * sigma)) * (1 + np.exp(-2 * x)) / 2
  def t1(fo):
    x = a * fo * fc / sigma
    return a * a * fc / sigma - a * fo / sigma * np.tanh(x)
  def t2(fo):
    x = a * fo * fc / sigma
    return a * a / sigma - (a * fo / sigma)**2 * (1 - np.tanh(x)**2)
  hi = mu + 12 * np.sqrt(sigma)
  norm = quad(pdf, 0, hi)[0]
  e = lambda f: quad(lambda fo: f(fo) * pdf(fo), 0, hi, limit=200)[0] / norm
  e_fo = e(lambda fo: fo)
  gn = a * a / sigma
  return dict(
    obs_rad=t2(e_fo) / gn,
    e_t2=e(t2) / gn,
    e_t1sq=e(lambda fo: t1(fo)**2) / gn,
    e_tan=e(lambda fo: t1(fo) / fc) / gn,
    neg=e(lambda fo: 1.0 * (t2(fo) < 0)),
    randy=(a * a / sigma) / gn)

if __name__ == "__main__":
  for name, fn in (("acentric", acentric), ("centric", centric)):
    print("%s (units: Gauss-Newton value)" % name)
    print("%7s %9s %9s %9s %9s %9s %7s %7s" % ("zeta", "obs_rad", "E[T'']", "E[T'^2]", "E[T'/fc]", "iso", "P(neg)", "randy"))
    for zeta in (0.1, 0.3, 0.5, 1, 1.5, 2, 3, 5, 10, 30):
      r = fn(zeta)
      iso = (r["e_t2"] + r["e_tan"]) / 2
      print("%7.2f %9.4f %9.4f %9.4f %9.4f %9.4f %7.3f %7.3f" % (zeta, r["obs_rad"], r["e_t2"], r["e_t1sq"], r["e_tan"], iso, r["neg"], r["randy"]))
