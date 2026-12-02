# Accuracy of scitbx's I1(x)/I0(x) (Abramowitz-Stegun polynomial fit,
# scitbx/math/bessel.h) and of its derivative, against the power series
# summed in log space. Run with build/bin/libtbx.python.
import scitbx.math, math

def series_ratio(x, terms=400):
  # I_nu(x) = sum (x/2)^(2k+nu) / (k! (k+nu)!), summed in logs, scaled e^-x
  def i(nu):
    s = 0.0
    for k in range(terms):
      lt = (2*k+nu)*math.log(x/2) - math.lgamma(k+1) - math.lgamma(k+nu+1)
      s += math.exp(lt - x)
    return s
  return i(1)/i(0)

print("%8s %14s %14s %10s %12s %12s %10s" % ("x", "scitbx", "series", "relerr", "fd_deriv", "1-m/x-m^2", "relerr_d"))
for x in [0.05, 0.2, 0.5, 1, 2, 3, 3.75, 5, 8, 12, 20, 40, 100, 300]:
  m = scitbx.math.bessel_i1_over_i0(x)
  h = 1e-4*max(1,x)
  fd = (scitbx.math.bessel_i1_over_i0(x+h)-scitbx.math.bessel_i1_over_i0(x-h))/(2*h)
  ref = series_ratio(x)
  an = 1-m/x-m*m
  print("%8.2f %14.10f %14.10f %10.2e %12.8f %12.8f %10.2e" % (x, m, ref, (m-ref)/ref, fd, an, (fd-an)/an))
