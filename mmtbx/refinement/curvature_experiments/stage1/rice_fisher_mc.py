# Monte Carlo Fisher information of the acentric Rice LL (llgi.h target_one_h,
# TEPS=1, E scale) and centric LL about Ec, vs D^2/V (the constant used by
# mmtbx/refinement/llgi_curvature.py before its 1/2 acentric factor).
# Run with build/bin/libtbx.python.
import numpy as np
from scipy.special import i1e, i0e
rng = np.random.default_rng(0)
N = 2000000
for D in (0.3, 0.6, 0.9):
  V = 1 - D*D
  for Ec in (0.5, 1.0, 2.0):
    mu = D*Ec
    z = mu + np.sqrt(V/2)*(rng.standard_normal(N) + 1j*rng.standard_normal(N))
    Eo = np.abs(z)
    X = 2*Eo*D*Ec/V
    g = -2*D*D*Ec/V + (2*Eo*D/V)*(i1e(X)/i0e(X))
    Fa = np.mean(g*g)
    zc = mu + np.sqrt(V)*rng.standard_normal(N)
    Eoc = np.abs(zc)
    Xc = 2*Eoc*D*Ec/V
    gc = -D*D*Ec/V + (Eoc*D/V)*np.tanh(Xc/2)
    Fc = np.mean(gc*gc)
    r = D*D/V
    print("D=%.1f Ec=%.1f  acentric J/(D^2/V)=%.3f  centric J/(D^2/V)=%.3f" % (D, Ec, Fa/r, Fc/r))
