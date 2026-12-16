#include <scitbx/array_family/initialiser.h>
#include <scitbx/matrix/eigensystem_qr.h>
#include <scitbx/matrix/eigensystem.h>
#include <scitbx/matrix/tests/utils.h>
#include <scitbx/random.h>
#include <scitbx/error.h>
#include <iostream>
#include <cmath>

namespace af = scitbx::af;
using namespace scitbx::matrix;

void check(matrix_t const& a, double tol) {
  int n = a.accessor()[0];
  eigensystem::real_symmetric_qr<double> es(a.const_ref());
  matrix_t v = es.vectors();
  vec_t lambda = es.values();
  SCITBX_ASSERT(v.accessor()[0] == a.accessor()[0]);
  SCITBX_ASSERT(v.accessor()[1] == a.accessor()[0]);
  SCITBX_ASSERT(lambda.size() == a.accessor()[0]);
  double scale = 1;
  for (int i=0; i<n; ++i) for (int j=0; j<n; ++j) {
    scale = std::max(scale, std::abs(a(i,j)));
  }
  scale *= n;
  // decreasing order
  for (int k=1; k<n; ++k) SCITBX_ASSERT(lambda[k-1] >= lambda[k]);
  // the same values as the cyclic Jacobi method
  eigensystem::real_symmetric<double> jacobi(a.const_ref());
  for (int k=0; k<n; ++k) {
    SCITBX_ASSERT(std::abs(lambda[k] - jacobi.values()[k]) < tol*scale);
  }
  // A v = lambda v
  for (int k=0; k<n; ++k) for (int i=0; i<n; ++i) {
    double av = 0;
    for (int j=0; j<n; ++j) av += a(i,j)*v(k,j);
    SCITBX_ASSERT(std::abs(av - lambda[k]*v(k,i)) < tol*scale);
  }
  // orthonormal vectors
  for (int k=0; k<n; ++k) for (int l=0; l<n; ++l) {
    double vv = 0;
    for (int i=0; i<n; ++i) vv += v(k,i)*v(l,i);
    SCITBX_ASSERT(std::abs(vv - (k == l ? 1 : 0)) < tol*n);
  }
}

void exercise_random() {
  scitbx::random::mersenne_twister rnd(0);
  int sizes[] = {2, 3, 5, 10, 100};
  for (int t=0; t<5; ++t) {
    int n = sizes[t];
    matrix_t a(dim(n, n));
    for (int i=0; i<n; ++i) for (int j=0; j<=i; ++j) {
      a(i,j) = a(j,i) = 2*rnd.random_double() - 1;
    }
    check(a, 1e-12);
  }
}

void exercise_lower_triangle() {
  matrix_t a(dim(3, 3));
  af::init(a) = 2, 9, 9,
                1, 3, 9,
                0, 1, 2;
  matrix_t s(dim(3, 3));
  af::init(s) = 2, 1, 0,
                1, 3, 1,
                0, 1, 2;
  eigensystem::real_symmetric_qr<double> es_a(a.const_ref());
  eigensystem::real_symmetric_qr<double> es_s(s.const_ref());
  SCITBX_ASSERT(es_a.values().all_eq(es_s.values()));
  SCITBX_ASSERT(es_a.vectors().all_eq(es_s.vectors()));
  // eigenvalues 4, 2, 1
  SCITBX_ASSERT(std::abs(es_s.values()[0] - 4) < 1e-14);
  SCITBX_ASSERT(std::abs(es_s.values()[1] - 2) < 1e-14);
  SCITBX_ASSERT(std::abs(es_s.values()[2] - 1) < 1e-14);
  check(s, 1e-14);
}

void exercise_special() {
  {
    matrix_t a(dim(1, 1));
    a(0,0) = -3;
    eigensystem::real_symmetric_qr<double> es(a.const_ref());
    SCITBX_ASSERT(es.values()[0] == -3);
    SCITBX_ASSERT(es.vectors()(0,0) == 1);
  }
  {
    matrix_t a(dim(4, 4));
    af::init(a) = 1, 0, 0, 0,
                  0, 4, 0, 0,
                  0, 0, -2, 0,
                  0, 0, 0, 3;
    eigensystem::real_symmetric_qr<double> es(a.const_ref());
    SCITBX_ASSERT(es.values()[0] == 4);
    SCITBX_ASSERT(es.values()[1] == 3);
    SCITBX_ASSERT(es.values()[2] == 1);
    SCITBX_ASSERT(es.values()[3] == -2);
    check(a, 1e-15);
  }
  {
    // repeated eigenvalues: 2 I + 3 u u^T with u = (1,1,1)/sqrt(3)
    matrix_t a(dim(3, 3));
    af::init(a) = 3, 1, 1,
                  1, 3, 1,
                  1, 1, 3;
    eigensystem::real_symmetric_qr<double> es(a.const_ref());
    SCITBX_ASSERT(std::abs(es.values()[0] - 5) < 1e-14);
    SCITBX_ASSERT(std::abs(es.values()[1] - 2) < 1e-14);
    SCITBX_ASSERT(std::abs(es.values()[2] - 2) < 1e-14);
    check(a, 1e-14);
  }
  {
    matrix_t a(dim(5, 5), 0.);
    check(a, 1e-15);
  }
  {
    matrix_t a(dim(0, 0));
    eigensystem::real_symmetric_qr<double> es(a.const_ref());
    SCITBX_ASSERT(es.values().size() == 0);
  }
}

int main() {
  exercise_random();
  exercise_lower_triangle();
  exercise_special();
  std::cout << "OK\n";
}
