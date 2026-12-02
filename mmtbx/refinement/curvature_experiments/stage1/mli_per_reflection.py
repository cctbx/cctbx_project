# servalcat's per-reflection second derivative for the intensity target is
# h = g^2 (servalcat/refine/xtal.py:280, the squared score). Compare it with
# the exact observed second derivative T'' and with the expected (Fisher)
# value, for the acentric intensity likelihood
#   p(Io | Fc) = int N(Io; F^2, sig^2) Rice(F; Fc, S) dF
# by quadrature in F and finite differences in Fc, sampling Io from the
# model at the true Fc. Units: S = 1, Fc = zeta (signal strength), sig as a
# fraction of the true intensity scale. Run with build/bin/libtbx.python.
import numpy as np
from scipy.special import i0e

def neg_log_p(io, sig, fc, s=1.0, n_grid=6000):
  hi = max(np.sqrt(max(io, 0) + 8 * sig), fc) + 8 * np.sqrt(s)
  f = np.linspace(1e-9, hi, n_grid)
  log_rice = np.log(2 * f / s) - (f - fc)**2 / s + np.log(i0e(2 * f * fc / s))
  log_gauss = -(io - f * f)**2 / (2 * sig * sig)
  lw = log_rice + log_gauss
  mx = lw.max()
  return -(mx + np.log(np.trapz(np.exp(lw - mx), f)))

def derivatives(io, sig, fc, h=None):
  if h is None:
    h = 1e-3 * max(fc, 0.1)
  tp = neg_log_p(io, sig, fc + h)
  t0 = neg_log_p(io, sig, fc)
  tm = neg_log_p(io, sig, fc - h)
  return (tp - tm) / (2 * h), (tp - 2 * t0 + tm) / (h * h)

if __name__ == "__main__":
  rng = np.random.default_rng(0)
  n = 400
  print("acentric MLI, units of 2/S (strong-signal Gauss-Newton of the amplitude target)")
  print("%6s %8s | %9s %9s %9s %9s %9s %9s" % ("zeta", "sig/Ic", "E[T'']", "E[g^2]", "sd(g^2)", "sd(T'')", "P(T''<0)", "T''(mode)"))
  for zeta in (0.5, 1.0, 2.0, 5.0):
    for sig_frac in (0.1, 0.5, 2.0):
      fc = zeta
      sig = sig_frac * fc * fc
      # sample Io from the model: F ~ Rice(fc, 1), Io = F^2 + sig N(0,1)
      z = fc + np.sqrt(0.5) * (rng.standard_normal(n) + 1j * rng.standard_normal(n))
      io = np.abs(z)**2 + sig * rng.standard_normal(n)
      g = np.empty(n); t2 = np.empty(n)
      for i in range(n):
        g[i], t2[i] = derivatives(io[i], sig, fc)
      gn = 2.0
      g_mode, t2_mode = derivatives(fc * fc, sig, fc)
      print("%6.2f %8.2f | %9.4f %9.4f %9.4f %9.4f %9.3f %9.4f" % (
        zeta, sig_frac, t2.mean() / gn, (g * g).mean() / gn, (g * g).std() / gn,
        t2.std() / gn, (t2 < 0).mean(), t2_mode / gn))
