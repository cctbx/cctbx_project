#include <scitbx/math/multiple_superposition.h>
#include <scitbx/random.h>
#include <scitbx/error.h>
#include <iostream>
#include <cmath>

using namespace scitbx;
namespace ms = scitbx::math::multiple_superposition;

typedef std::vector<af::shared<vec3<double> > > site_sets_t;
typedef std::vector<af::shared<bool> > selections_t;

// copies of one set, each turned and shifted at random, with noise of size noise
site_sets_t
copies(scitbx::random::mersenne_twister& rnd, int n, int m, double noise) {
  af::shared<vec3<double> > base;
  for (int k=0; k<m; ++k) {
    base.push_back(vec3<double>(rnd.random_double(3, 20).begin()));
  }
  site_sets_t result(n);
  for (int i=0; i<n; ++i) {
    mat3<double> r = rnd.random_double_r3_rotation_matrix();
    vec3<double> t(rnd.random_double(3, 10).begin());
    for (int k=0; k<m; ++k) {
      vec3<double> e(rnd.random_double(3, noise).begin());
      result[i].push_back(r * base[k] + t + e);
    }
  }
  return result;
}

// each set its own array, as copies of an af::shared share the storage
selections_t
all_present(int n, int m) {
  selections_t result;
  for (int i=0; i<n; ++i) result.push_back(af::shared<bool>(m, true));
  return result;
}

void
check_proper(ms::wang_snoeyink<double> const& sup) {
  af::shared<mat3<double> > rotations = sup.rotations();
  for (std::size_t i=0; i<rotations.size(); ++i) {
    mat3<double> const& r = rotations[i];
    SCITBX_ASSERT(std::abs(r.determinant() - 1) < 1e-12);
    mat3<double> rrt = r * r.transpose();
    for (int j=0; j<9; ++j) {
      SCITBX_ASSERT(std::abs(rrt[j] - (j % 4 == 0 ? 1 : 0)) < 1e-12);
    }
  }
}

// the moved sets coincide where present, and with the average
void
check_coincide(ms::wang_snoeyink<double> const& sup, selections_t const& present, double tol) {
  site_sets_t moved = sup.transformed_sites();
  af::shared<vec3<double> > average = sup.average_structure();
  for (std::size_t i=0; i<moved.size(); ++i) {
    for (std::size_t k=0; k<average.size(); ++k) {
      if (present[i][k]) {
        SCITBX_ASSERT((moved[i][k] - average[k]).length() < tol);
      }
    }
  }
  af::shared<double> squares = sup.distance_squares_from_average_structure();
  for (std::size_t k=0; k<squares.size(); ++k) {
    SCITBX_ASSERT(squares[k] < tol*tol);
  }
  af::shared<double> weighted = sup.weighted_rmsds();
  af::shared<double> unweighted = sup.unweighted_rmsds();
  for (std::size_t i=0; i<moved.size(); ++i) {
    SCITBX_ASSERT(weighted[i] < tol);
    SCITBX_ASSERT(unweighted[i] < tol);
  }
  SCITBX_ASSERT(sup.residual() < tol*tol);
}

// for_quaternion is the weighted squared error with left rotated
void
exercise_error_on_rotation() {
  scitbx::random::mersenne_twister rnd(0);
  int m = 20;
  af::shared<vec3<double> > left, right;
  af::shared<double> weights = rnd.random_double(m);
  for (int k=0; k<m; ++k) {
    left.push_back(vec3<double>(rnd.random_double(3, 10).begin()));
    right.push_back(vec3<double>(rnd.random_double(3, 10).begin()));
  }
  ms::error_on_rotation<double> eor(left.const_ref(), right.const_ref(), weights.const_ref());
  for (int trial=0; trial<5; ++trial) {
    af::shared<double> v = rnd.random_double(4);
    af::tiny<double, 4> q;
    double norm = 0;
    for (int j=0; j<4; ++j) norm += (v[j] - 0.5) * (v[j] - 0.5);
    for (int j=0; j<4; ++j) q[j] = (v[j] - 0.5) / std::sqrt(norm);
    mat3<double> r = ms::quaternion_to_rotmat(q);
    double square = 0;
    for (int k=0; k<m; ++k) {
      square += weights[k] * (r * left[k] - right[k]).length_sq();
    }
    SCITBX_ASSERT(std::abs(eor.for_quaternion(q) - square) < 1e-9 * square);
  }
  // the best rotation does at least as well as any other
  af::tiny<double, 4> best = eor.best_rotation();
  double least = eor.for_quaternion(best);
  for (int trial=0; trial<20; ++trial) {
    af::shared<double> v = rnd.random_double(4);
    af::tiny<double, 4> q;
    double norm = 0;
    for (int j=0; j<4; ++j) norm += (v[j] - 0.5) * (v[j] - 0.5);
    for (int j=0; j<4; ++j) q[j] = (v[j] - 0.5) / std::sqrt(norm);
    SCITBX_ASSERT(least <= eor.for_quaternion(q) + 1e-9);
  }
}

void
exercise_exact() {
  scitbx::random::mersenne_twister rnd(1);
  int sizes[] = {2, 3, 6};
  for (int t=0; t<3; ++t) {
    int n = sizes[t];
    int m = 50;
    site_sets_t sites = copies(rnd, n, m, 0);
    selections_t present = all_present(n, m);
    ms::wang_snoeyink<double> sup(sites, present, af::shared<double>(m, 1.).const_ref());
    SCITBX_ASSERT(sup.iterate(1.e-10));
    check_proper(sup);
    check_coincide(sup, present, 1e-6);
  }
}

void
exercise_gaps() {
  scitbx::random::mersenne_twister rnd(2);
  int n = 4;
  int m = 60;
  site_sets_t sites = copies(rnd, n, m, 0);
  selections_t present = all_present(n, m);
  // every column keeps at least two sites
  for (int k=0; k<m; ++k) {
    for (int i=2; i<n; ++i) {
      if ((k + i) % 3 == 0) present[i][k] = false;
    }
  }
  ms::wang_snoeyink<double> sup(sites, present, af::shared<double>(m, 1.).const_ref());
  SCITBX_ASSERT(sup.iterate(1.e-10));
  check_proper(sup);
  check_coincide(sup, present, 1e-5); // with gaps the convergence is slower
}

// a block of sites moved in one set is weighted out, the rest then coincide
void
exercise_robust() {
  scitbx::random::mersenne_twister rnd(3);
  int n = 3;
  int m = 60;
  site_sets_t sites = copies(rnd, n, m, 0);
  for (int k=0; k<8; ++k) {
    sites[2][k] += vec3<double>(15, 0, 0);
  }
  selections_t present = all_present(n, m);
  af::shared<double> weights(m, 1.);
  ms::wang_snoeyink<double> sup(sites, present, weights.const_ref());
  ms::robust_resistant_weight_scheme<double> scheme(4);
  for (int cycle=0; cycle<50; ++cycle) {
    sup.iterate(1.e-10);
    af::shared<double> next = scheme.for_difference_squares(
      sup.distance_squares_from_average_structure().const_ref());
    SCITBX_ASSERT(sup.prepare_new_weights(next.const_ref()));
    sup.set_new_weights();
  }
  sup.iterate(1.e-10);
  af::shared<double> weighted = sup.weighted_rmsds();
  for (int i=0; i<n; ++i) SCITBX_ASSERT(weighted[i] < 1e-6);
  af::shared<double> squares = sup.distance_squares_from_average_structure();
  for (int k=0; k<8; ++k) SCITBX_ASSERT(squares[k] > 4);
  for (int k=8; k<m; ++k) SCITBX_ASSERT(squares[k] < 1e-12);
  af::shared<double> next = scheme.for_difference_squares(squares.const_ref());
  for (int k=0; k<8; ++k) SCITBX_ASSERT(next[k] == 0);
  for (int k=8; k<m; ++k) SCITBX_ASSERT(std::abs(next[k] - 1) < 1e-12);
  af::shared<double> unit = ms::unit_weight_scheme<double>().for_difference_squares(squares.const_ref());
  SCITBX_ASSERT(unit.size() == static_cast<std::size_t>(m));
  for (int k=0; k<m; ++k) SCITBX_ASSERT(unit[k] == 1);
}

void
exercise_noise() {
  // the residual does not rise on iteration
  scitbx::random::mersenne_twister rnd(4);
  int n = 5;
  int m = 40;
  site_sets_t sites = copies(rnd, n, m, 0.5);
  ms::wang_snoeyink<double> sup(sites, all_present(n, m), af::shared<double>(m, 1.).const_ref());
  double residual = sup.residual();
  for (int cycle=0; cycle<10; ++cycle) {
    sup.full_iteration();
    SCITBX_ASSERT(sup.residual() <= residual + 1e-9);
    residual = sup.residual();
  }
  check_proper(sup);
}

void
exercise_errors() {
  scitbx::random::mersenne_twister rnd(5);
  int n = 3;
  int m = 10;
  site_sets_t sites = copies(rnd, n, m, 0);
  {
    selections_t present = all_present(n, m);
    present[1][4] = false;
    present[2][4] = false;
    bool thrown = false;
    try {
      ms::wang_snoeyink<double> sup(sites, present, af::shared<double>(m, 1.).const_ref());
    }
    catch (scitbx::error const&) {
      thrown = true;
    }
    SCITBX_ASSERT(thrown);
  }
  {
    bool thrown = false;
    try {
      ms::wang_snoeyink<double> sup(sites, all_present(n, m), af::shared<double>(m, 0.).const_ref());
    }
    catch (scitbx::error const&) {
      thrown = true;
    }
    SCITBX_ASSERT(thrown);
  }
  {
    // zero weights on the sites of one set are refused, and change nothing
    selections_t present = all_present(n, m);
    for (int k=0; k<5; ++k) present[2][k] = false;
    ms::wang_snoeyink<double> sup(sites, present, af::shared<double>(m, 1.).const_ref());
    ms::wang_snoeyink<double> same(sites, present, af::shared<double>(m, 1.).const_ref());
    af::shared<double> weights(m, 1.);
    for (int k=5; k<m; ++k) weights[k] = 0;
    SCITBX_ASSERT(!sup.prepare_new_weights(weights.const_ref()));
    sup.set_new_weights();
    same.set_new_weights();
    SCITBX_ASSERT(sup.weighted_rmsds().all_eq(same.weighted_rmsds()));
    SCITBX_ASSERT(sup.average_structure().all_eq(same.average_structure()));
  }
}

int main() {
  exercise_error_on_rotation();
  exercise_exact();
  exercise_gaps();
  exercise_robust();
  exercise_noise();
  exercise_errors();
  std::cout << "OK\n";
}
