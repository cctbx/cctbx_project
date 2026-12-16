/// Eigenvalues and eigenvectors of a real symmetric matrix by the symmetric QR method

#ifndef SCITBX_MATRIX_EIGENSYSTEM_QR_H
#define SCITBX_MATRIX_EIGENSYSTEM_QR_H

#include <scitbx/array_family/accessors/mat_grid.h>
#include <scitbx/array_family/versa.h>
#include <scitbx/array_family/shared.h>
#include <scitbx/array_family/accessors/c_grid.h>
#include <scitbx/array_family/ref.h>
#include <scitbx/error.h>
#include <algorithm>
#include <cmath>
#include <limits>

namespace scitbx { namespace matrix { namespace eigensystem {

  //! Group of associated eigenvectors and eigenvalues.
  /**
    Householder reduction to tridiagonal form followed by the implicit QL
    method (c.f. Golub and Van Loan, section 8.3), several times faster than
    the cyclic Jacobi method of real_symmetric.

    The code is the EISPACK tred2 and tql2 by way of JAMA, public domain,
    in the same arithmetic order. The work matrix holds the transpose of
    the JAMA one, so that the eigenvectors end up in its rows.

    Only the lower triangle of the input matrix is read.
  */
  template <typename FloatType = double>
  class real_symmetric_qr
  {
    public:
      //! Default constructor.
      real_symmetric_qr() {}

      /*! \brief Determines the eigenvectors and eigenvalues of the
          real-symmetric square matrix.
       */
      real_symmetric_qr(
        af::const_ref<FloatType, af::mat_grid> const& m);

      //! The list of eigenvectors, one per row.
      af::versa<FloatType, af::c_grid<2> >
      vectors() const { return vectors_; }

      //! The eigenvalues, in decreasing order.
      af::shared<FloatType>
      values() const { return values_; }

    private:
      af::versa<FloatType, af::c_grid<2> > vectors_;
      af::shared<FloatType> values_;

      void
      tridiagonalise(FloatType* v, FloatType* d, FloatType* e, int n);

      void
      diagonalise(FloatType* v, FloatType* d, FloatType* e, int n);
  };

  template <typename FloatType>
  real_symmetric_qr<FloatType>::real_symmetric_qr(
    af::const_ref<FloatType, af::mat_grid> const& m)
  {
    SCITBX_ASSERT(m.is_square());
    int n = static_cast<int>(m.n_rows());
    vectors_.resize(af::c_grid<2>(n, n));
    values_.resize(n);
    if (n == 0) return;
    FloatType* v = vectors_.begin();
    for (int i = 0; i < n; i++) {
      for (int j = 0; j <= i; j++) {
        v[i*n+j] = m(i, j);
        v[j*n+i] = m(i, j);
      }
    }
    af::shared<FloatType> e(n);
    tridiagonalise(v, values_.begin(), e.begin(), n);
    diagonalise(v, values_.begin(), e.begin(), n);
    std::reverse(values_.begin(), values_.end());
    for (int i = 0; i < n/2; i++) {
      std::swap_ranges(v+i*n, v+(i+1)*n, v+(n-1-i)*n);
    }
  }

  /* Householder reduction to tridiagonal form (tred2), v[j*n+i] standing
     for V[i][j] of JAMA.
   */
  template <typename FloatType>
  void
  real_symmetric_qr<FloatType>::tridiagonalise(
    FloatType* v, FloatType* d, FloatType* e, int n)
  {
    for (int j = 0; j < n; j++) {
      d[j] = v[j*n+n-1];
    }
    for (int i = n-1; i > 0; i--) {
      FloatType scale = 0;
      FloatType h = 0;
      for (int k = 0; k < i; k++) {
        scale = scale + std::abs(d[k]);
      }
      if (scale == 0) {
        e[i] = d[i-1];
        for (int j = 0; j < i; j++) {
          d[j] = v[j*n+i-1];
          v[j*n+i] = 0;
          v[i*n+j] = 0;
        }
      }
      else {
        for (int k = 0; k < i; k++) {
          d[k] /= scale;
          h += d[k] * d[k];
        }
        FloatType f = d[i-1];
        FloatType g = std::sqrt(h);
        if (f > 0) {
          g = -g;
        }
        e[i] = scale * g;
        h = h - f * g;
        d[i-1] = f - g;
        for (int j = 0; j < i; j++) {
          e[j] = 0;
        }
        for (int j = 0; j < i; j++) {
          f = d[j];
          v[i*n+j] = f;
          g = e[j] + v[j*n+j] * f;
          for (int k = j+1; k <= i-1; k++) {
            g += v[j*n+k] * d[k];
            e[k] += v[j*n+k] * f;
          }
          e[j] = g;
        }
        f = 0;
        for (int j = 0; j < i; j++) {
          e[j] /= h;
          f += e[j] * d[j];
        }
        FloatType hh = f / (h + h);
        for (int j = 0; j < i; j++) {
          e[j] -= hh * d[j];
        }
        for (int j = 0; j < i; j++) {
          f = d[j];
          g = e[j];
          for (int k = j; k <= i-1; k++) {
            v[j*n+k] -= (f * e[k] + g * d[k]);
          }
          d[j] = v[j*n+i-1];
          v[j*n+i] = 0;
        }
      }
      d[i] = h;
    }
    for (int i = 0; i < n-1; i++) {
      v[i*n+n-1] = v[i*n+i];
      v[i*n+i] = 1;
      FloatType h = d[i+1];
      if (h != 0) {
        for (int k = 0; k <= i; k++) {
          d[k] = v[(i+1)*n+k] / h;
        }
        for (int j = 0; j <= i; j++) {
          FloatType g = 0;
          for (int k = 0; k <= i; k++) {
            g += v[(i+1)*n+k] * v[j*n+k];
          }
          for (int k = 0; k <= i; k++) {
            v[j*n+k] -= g * d[k];
          }
        }
      }
      for (int k = 0; k <= i; k++) {
        v[(i+1)*n+k] = 0;
      }
    }
    for (int j = 0; j < n; j++) {
      d[j] = v[j*n+n-1];
      v[j*n+n-1] = 0;
    }
    v[(n-1)*n+n-1] = 1;
    e[0] = 0;
  }

  /* Implicit QL method on the tridiagonal matrix (tql2), the eigenvalues
     left in increasing order.
   */
  template <typename FloatType>
  void
  real_symmetric_qr<FloatType>::diagonalise(
    FloatType* v, FloatType* d, FloatType* e, int n)
  {
    for (int i = 1; i < n; i++) {
      e[i-1] = e[i];
    }
    e[n-1] = 0;
    FloatType f = 0;
    FloatType tst1 = 0;
    FloatType eps = std::numeric_limits<FloatType>::epsilon();
    for (int l = 0; l < n; l++) {
      tst1 = std::max(tst1, std::abs(d[l]) + std::abs(e[l]));
      int m = l;
      // e[n-1] = 0 stops the search at n-1
      while (m < n) {
        if (std::abs(e[m]) <= eps*tst1) {
          break;
        }
        m++;
      }
      if (m > l) {
        do {
          FloatType g = d[l];
          FloatType p = (d[l+1] - g) / (2.0 * e[l]);
          FloatType r = std::hypot(p, FloatType(1));
          if (p < 0) {
            r = -r;
          }
          d[l] = e[l] / (p + r);
          d[l+1] = e[l] * (p + r);
          FloatType dl1 = d[l+1];
          FloatType h = g - d[l];
          for (int i = l+2; i < n; i++) {
            d[i] -= h;
          }
          f = f + h;
          p = d[m];
          FloatType c = 1;
          FloatType c2 = c;
          FloatType c3 = c;
          FloatType el1 = e[l+1];
          FloatType s = 0;
          FloatType s2 = 0;
          for (int i = m-1; i >= l; i--) {
            c3 = c2;
            c2 = c;
            s2 = s;
            g = c * e[i];
            h = c * p;
            r = std::hypot(p, e[i]);
            e[i+1] = s * r;
            s = e[i] / r;
            c = p / r;
            p = c * d[i] - s * g;
            d[i+1] = h + s * (c * g + s * d[i]);
            FloatType* vi = v+i*n;
            FloatType* vi1 = v+(i+1)*n;
            for (int k = 0; k < n; k++) {
              h = vi1[k];
              vi1[k] = s * vi[k] + c * h;
              vi[k] = c * vi[k] - s * h;
            }
          }
          p = -s * s2 * c3 * el1 * e[l] / dl1;
          e[l] = s * p;
          d[l] = c * p;
        }
        while (std::abs(e[l]) > eps*tst1);
      }
      d[l] = d[l] + f;
      e[l] = 0;
    }
    for (int i = 0; i < n-1; i++) {
      int k = i;
      FloatType p = d[i];
      for (int j = i+1; j < n; j++) {
        if (d[j] < p) {
          k = j;
          p = d[j];
        }
      }
      if (k != i) {
        d[k] = d[i];
        d[i] = p;
        std::swap_ranges(v+i*n, v+(i+1)*n, v+k*n);
      }
    }
  }

}}} // namespace scitbx::matrix::eigensystem

#endif // SCITBX_MATRIX_EIGENSYSTEM_QR_H
