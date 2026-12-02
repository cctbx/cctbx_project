# Check the closed form of the exact MLI (acentric) derivatives
#   T'  = 2Fc/S - (2/S) E[F m]
#   T'' = 2/S - (4/S^2) ( E[F^2 m'] + Var[F m] )
# where E, Var are over the posterior p(F | Io, Fc) propto
# (2F/S) exp(-(F^2+Fc^2)/S) I0(2 F Fc/S) N(Io; F^2, sig^2), m = I1/I0(2 F Fc/S),
# against finite differences of -log p(Io | Fc) by quadrature (S = 1).
# Run with build/bin/libtbx.python.
import numpy as np
from scipy.special import i0e, i1e
from mmtbx.refinement.curvature_experiments.stage1.mli_per_reflection import (
  neg_log_p, derivatives)
from mmtbx.refinement.curvature_experiments.stage1.rice_per_reflection import (
  m_prime)

def posterior_terms(io, sig, fc, s=1.0, n_grid=6000):
  hi = max(np.sqrt(max(io, 0) + 8 * sig), fc) + 8 * np.sqrt(s)
  f = np.linspace(1e-9, hi, n_grid)
  x = 2 * f * fc / s
  lw = np.log(2 * f / s) - (f - fc)**2 / s + np.log(i0e(x)) - (io - f * f)**2 / (2 * sig**2)
  w = np.exp(lw - lw.max()); w /= np.trapz(w, f)
  m = i1e(x) / i0e(x)
  e = lambda g: np.trapz(g * w, f)
  e_fm = e(f * m)
  var_fm = e((f * m)**2) - e_fm**2
  e_f2mp = e(f * f * m_prime(x))
  return 2 * fc / s - 2 / s * e_fm, 2 / s - 4 / s**2 * (e_f2mp + var_fm)

rng = np.random.default_rng(1)
print("%6s %7s %9s | %11s %11s | %11s %11s" % ("fc", "sig", "io", "T' closed", "T' fd", "T'' closed", "T'' fd"))
for fc, sig in ((0.5, 0.1), (1.0, 0.5), (2.0, 1.0), (5.0, 10.0), (1.0, 3.0)):
  for trial in range(2):
    z = fc + np.sqrt(0.5) * (rng.standard_normal() + 1j * rng.standard_normal())
    io = abs(z)**2 + sig * rng.standard_normal()
    g_c, h_c = posterior_terms(io, sig, fc)
    g_f, h_f = derivatives(io, sig, fc)
    print("%6.2f %7.2f %9.4f | %11.6f %11.6f | %11.6f %11.6f" % (fc, sig, io, g_c, g_f, h_c, h_f))
