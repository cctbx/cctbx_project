# Asymptotic expansion of d(I1/I0)/dx in u = 1/x with exact rational
# coefficients, and accuracy of the series and asymptotic branches against a
# finite difference of the exact ratio. Run with build/bin/libtbx.python.
from fractions import Fraction as Fr
import math
from mmtbx.regression.tst_refinement_curvatures import exact_i1_over_i0
K = 8
def a(nu, k):
  p = Fr(1)
  for j in range(1, k+1): p *= (4*nu*nu - (2*j-1)**2)
  return p / (math.factorial(k) * 8**k)
# I_nu ~ e^x/sqrt(2 pi x) sum_k (-1)^k a_k(nu) u^k, u = 1/x
N = [(-1)**k * a(1, k) for k in range(K+1)]
D = [(-1)**k * a(0, k) for k in range(K+1)]
# m = N/D as a series in u
m = []
for k in range(K+1):
  s = N[k] - sum(D[j]*m[k-j] for j in range(1, k+1))
  m.append(s / D[0])
# dm/dx = -u^2 dm/du = -sum_k k m_k u^(k+1)
mp = [Fr(0), Fr(0)] + [-k*m[k] for k in range(1, K)]   # coefficient of u^(k+1)
print("m coefficients (u^k):", [str(c) for c in m])
print("m' coefficients (u^k):", [str(c) for c in mp])
def series_mprime(x, n_terms=120):
  t0, t1, s0, s1 = 1.0, x/2, 1.0, x/2
  q = x*x/4
  for k in range(n_terms):
    t0 *= q/((k+1)*(k+1)); t1 *= q/((k+1)*(k+2)); s0 += t0; s1 += t1
  m = s1/s0
  return 1 - m/x - m*m
def asym_mprime(x, order):
  u = 1/x
  return sum(float(mp[k])*u**k for k in range(2, order+1))
print("%8s %14s %14s %10s %14s %10s %14s %10s" % ("x","fd_exact","series120","rel","asym6","rel","asym8","rel"))
for x in [0.5, 2, 5, 10, 20, 30, 40, 60, 100, 300, 1000, 5000]:
  h = 1e-3*max(1,x)
  fd = (exact_i1_over_i0(x+h)-exact_i1_over_i0(x-h))/(2*h)
  se = series_mprime(x) if x <= 80 else float("nan")
  a6 = asym_mprime(x, 6); a8 = asym_mprime(x, 8)
  print("%8.1f %14.8e %14.8e %10.1e %14.8e %10.1e %14.8e %10.1e" % (x, fd, se, (se-fd)/fd, a6, (a6-fd)/fd, a8, (a8-fd)/fd))
