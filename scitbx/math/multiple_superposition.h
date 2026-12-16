/// Multiple superposition of site sets with gaps

#ifndef SCITBX_MATH_MULTIPLE_SUPERPOSITION_H
#define SCITBX_MATH_MULTIPLE_SUPERPOSITION_H

#include <scitbx/matrix/eigensystem.h>
#include <scitbx/array_family/shared.h>
#include <scitbx/array_family/tiny.h>
#include <scitbx/array_family/ref_reductions.h>
#include <scitbx/array_family/accessors/mat_grid.h>
#include <scitbx/vec3.h>
#include <scitbx/mat3.h>
#include <scitbx/error.h>
#include <vector>
#include <cmath>

namespace scitbx { namespace math { namespace multiple_superposition {

  //! Rotation matrix of the unit quaternion (l, m, n, s), s the scalar part.
  template <typename FloatType>
  mat3<FloatType>
  quaternion_to_rotmat(af::tiny<FloatType, 4> const& q)
  {
    FloatType l = q[0];
    FloatType m = q[1];
    FloatType n = q[2];
    FloatType s = q[3];
    return mat3<FloatType>(
      l*l - m*m - n*n + s*s,
      2 * (l*m - n*s),
      2 * (l*n + m*s),
      2 * (l*m + n*s),
      -l*l + m*m - n*n + s*s,
      2 * (m*n - l*s),
      2 * (l*n - m*s),
      2 * (m*n + l*s),
      -l*l - m*m + n*n + s*s);
  }

  //! Weighted squared error of two site sets as a function of the rotation.
  /**
    The quadratic form in the unit quaternion of Diamond, Acta Cryst A44,
    211-216 (1988). The arithmetic is that of ErrorOnRotation in
    multiple_superposition.py, in the same order.
   */
  template <typename FloatType=double>
  class error_on_rotation
  {
    public:
      //! Default constructor.
      error_on_rotation() {}

      //! The error of left on right, both centred.
      error_on_rotation(
        af::const_ref<vec3<FloatType> > const& left,
        af::const_ref<vec3<FloatType> > const& right,
        af::const_ref<FloatType> const& weights);

      //! The squared error with left rotated by q, not below zero.
      FloatType
      for_quaternion(af::tiny<FloatType, 4> const& q) const;

      //! The unit quaternion of the least error.
      af::tiny<FloatType, 4>
      best_rotation() const;

      //! The squared error without rotation.
      FloatType e;

      //! The 4 x 4 matrix of the quadratic form, by rows.
      af::tiny<FloatType, 16> p;
  };

  template <typename FloatType>
  error_on_rotation<FloatType>::error_on_rotation(
    af::const_ref<vec3<FloatType> > const& left,
    af::const_ref<vec3<FloatType> > const& right,
    af::const_ref<FloatType> const& weights)
  {
    SCITBX_ASSERT(left.size() == right.size());
    SCITBX_ASSERT(left.size() == weights.size());
    e = 0;
    FloatType m[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};
    for (std::size_t i = 0; i < left.size(); i++) {
      vec3<FloatType> d = left[i] - right[i];
      e += (d * d) * weights[i];
      for (int j = 0; j < 3; j++) {
        FloatType wa = weights[i] * left[i][j];
        for (int k = 0; k < 3; k++) {
          m[j*3+k] += wa * right[i][k];
        }
      }
    }
    FloatType trace = m[0] + m[4] + m[8];
    FloatType v[3] = { m[5] - m[7], m[6] - m[2], m[1] - m[3] };
    for (int j = 0; j < 3; j++) {
      for (int k = 0; k < 3; k++) {
        p[j*4+k] = m[j*3+k] + m[k*3+j];
      }
      p[j*4+j] -= 2 * trace;
      p[j*4+3] = v[j];
      p[12+j] = v[j];
    }
    p[15] = 0;
  }

  template <typename FloatType>
  FloatType
  error_on_rotation<FloatType>::for_quaternion(
    af::tiny<FloatType, 4> const& q) const
  {
    FloatType qpq = 0;
    for (int k = 0; k < 4; k++) {
      FloatType row = 0;
      for (int j = 0; j < 4; j++) {
        row += q[j] * p[j*4+k];
      }
      qpq += row * q[k];
    }
    FloatType square = e - 2 * qpq;
    return (0 <= square ? square : 0);
  }

  template <typename FloatType>
  af::tiny<FloatType, 4>
  error_on_rotation<FloatType>::best_rotation() const
  {
    matrix::eigensystem::real_symmetric<FloatType> eigen(
      af::const_ref<FloatType, af::mat_grid>(p.begin(), af::mat_grid(4, 4)));
    af::tiny<FloatType, 4> result;
    for (int k = 0; k < 4; k++) {
      result[k] = eigen.vectors()[k];
    }
    return result;
  }

  //! Multiple superposition of site sets with gaps.
  /**
    Wang and Snoeyink, Multiple structure alignment by optimal RMSD
    implies that the average structure is a consensus, Comput Syst
    Bioinformatics Conf (2006) 79-87. Each set is rotated in turn onto
    the weighted average of the sites present in each column.

    The C++ of WangSnoeyinkAlgorithm and iterate in
    multiple_superposition.py, with the same arithmetic in the same order.
   */
  template <typename FloatType=double>
  class wang_snoeyink
  {
    public:
      /*! \brief The sets start unrotated; selections mark the sites present,
          at least two in every column.
       */
      wang_snoeyink(
        std::vector<af::shared<vec3<FloatType> > > const& site_sets,
        std::vector<af::shared<bool> > const& selections,
        af::const_ref<FloatType> const& weights);

      //! False, with nothing changed, if the weights of a set sum to zero.
      bool
      prepare_new_weights(af::const_ref<FloatType> const& weights);

      //! The weights prepared last take effect.
      void
      set_new_weights();

      //! Each set rotated onto the current average.
      void
      full_iteration();

      //! Sum of the squared errors on the average, each by its weight sum.
      FloatType
      residual() const;

      /*! \brief Full iterations until the residual changes by less than
          convergence. False if it rose by more than tolerance for each site
          or after iterations; the sets are left as the last iteration made
          them.
       */
      bool
      iterate(
        FloatType convergence,
        FloatType tolerance=1.e-8,
        int iterations=100);

      //! Rotation of each set.
      af::shared<mat3<FloatType> >
      rotations() const;

      //! Translation of each set, after its rotation.
      af::shared<vec3<FloatType> >
      translations() const;

      //! The sites of each set moved.
      std::vector<af::shared<vec3<FloatType> > >
      transformed_sites() const;

      //! Mean of the moved sites present in each column.
      af::shared<vec3<FloatType> >
      average_structure() const;

      //! Squared distances from the average in each column, over the count less one.
      af::shared<FloatType>
      distance_squares_from_average_structure() const;

      //! Rms deviation of each set from the others, by the weights.
      af::shared<FloatType>
      weighted_rmsds() const;

      //! Rms deviation of each set from the others, over the sites present.
      af::shared<FloatType>
      unweighted_rmsds() const;

    private:
      std::vector<af::shared<vec3<FloatType> > > site_sets_;
      std::vector<af::shared<bool> > selections_;
      af::shared<FloatType> norms_;
      std::vector<af::tiny<FloatType, 4> > qs_;
      std::vector<af::shared<FloatType> > weights_;
      std::vector<af::shared<FloatType> > next_weights_;
      af::shared<FloatType> sums_;
      af::shared<FloatType> next_sums_;
      af::shared<vec3<FloatType> > centroids_;
      af::shared<vec3<FloatType> > origins_;
      std::vector<error_on_rotation<FloatType> > errors_;

      void
      calculate_superposition_errors();

      af::shared<vec3<FloatType> >
      average_of(
        std::vector<af::shared<vec3<FloatType> > >& transformed) const;

      af::shared<FloatType>
      rmsds(std::vector<af::shared<FloatType> > const& weights) const;
  };

  template <typename FloatType>
  wang_snoeyink<FloatType>::wang_snoeyink(
    std::vector<af::shared<vec3<FloatType> > > const& site_sets,
    std::vector<af::shared<bool> > const& selections,
    af::const_ref<FloatType> const& weights)
  :
    site_sets_(site_sets),
    selections_(selections)
  {
    std::size_t n = site_sets_.size();
    SCITBX_ASSERT(n >= 2);
    SCITBX_ASSERT(selections_.size() == n);
    std::size_t m = site_sets_[0].size();
    for (std::size_t i = 0; i < n; i++) {
      SCITBX_ASSERT(site_sets_[i].size() == m);
      SCITBX_ASSERT(selections_[i].size() == m);
    }
    norms_.resize(m, 0);
    for (std::size_t k = 0; k < m; k++) {
      for (std::size_t i = 0; i < n; i++) {
        norms_[k] += selections_[i][k] ? 1 : 0;
      }
      if (!(2 <= norms_[k])) {
        throw error("Single positions in supplied site sets");
      }
    }
    qs_.assign(n, af::tiny<FloatType, 4>(0, 0, 0, 1));
    origins_.resize(n, vec3<FloatType>(0, 0, 0));
    if (!prepare_new_weights(weights)) {
      throw error("Zero weights");
    }
    set_new_weights();
  }

  template <typename FloatType>
  bool
  wang_snoeyink<FloatType>::prepare_new_weights(
    af::const_ref<FloatType> const& weights)
  {
    SCITBX_ASSERT(weights.size() == norms_.size());
    std::vector<af::shared<FloatType> > atomic(site_sets_.size());
    af::shared<FloatType> sums(site_sets_.size());
    for (std::size_t i = 0; i < site_sets_.size(); i++) {
      atomic[i] = af::shared<FloatType>(weights.begin(), weights.end());
      for (std::size_t k = 0; k < weights.size(); k++) {
        if (!selections_[i][k]) atomic[i][k] = 0;
      }
      sums[i] = af::sum(atomic[i].const_ref());
      if (!(0 < sums[i])) return false;
    }
    next_weights_ = atomic;
    next_sums_ = sums;
    return true;
  }

  template <typename FloatType>
  void
  wang_snoeyink<FloatType>::set_new_weights()
  {
    weights_ = next_weights_;
    sums_ = next_sums_;
    centroids_.clear();
    for (std::size_t i = 0; i < site_sets_.size(); i++) {
      centroids_.push_back(
        af::mean_weighted(site_sets_[i].const_ref(), weights_[i].const_ref()));
    }
    calculate_superposition_errors();
  }

  template <typename FloatType>
  void
  wang_snoeyink<FloatType>::calculate_superposition_errors()
  {
    af::shared<vec3<FloatType> > average = average_structure();
    std::size_t m = average.size();
    errors_.clear();
    for (std::size_t i = 0; i < site_sets_.size(); i++) {
      origins_[i] = af::mean_weighted(average.const_ref(), weights_[i].const_ref());
      af::shared<vec3<FloatType> > left(m);
      af::shared<vec3<FloatType> > right(m);
      for (std::size_t k = 0; k < m; k++) {
        left[k] = site_sets_[i][k] - centroids_[i];
        right[k] = average[k] - origins_[i];
      }
      errors_.push_back(error_on_rotation<FloatType>(
        left.const_ref(), right.const_ref(), weights_[i].const_ref()));
    }
  }

  template <typename FloatType>
  void
  wang_snoeyink<FloatType>::full_iteration()
  {
    for (std::size_t i = 0; i < errors_.size(); i++) {
      qs_[i] = errors_[i].best_rotation();
    }
    calculate_superposition_errors();
  }

  template <typename FloatType>
  FloatType
  wang_snoeyink<FloatType>::residual() const
  {
    FloatType result = 0;
    for (std::size_t i = 0; i < errors_.size(); i++) {
      result += errors_[i].for_quaternion(qs_[i]) / sums_[i];
    }
    return result;
  }

  template <typename FloatType>
  bool
  wang_snoeyink<FloatType>::iterate(
    FloatType convergence,
    FloatType tolerance,
    int iterations)
  {
    SCITBX_ASSERT(0 < convergence);
    FloatType residual_ = residual();
    int count = 0;
    tolerance *= static_cast<FloatType>(site_sets_.size() * norms_.size());
    while (true) {
      full_iteration();
      FloatType new_residual = residual();
      FloatType diff = new_residual - residual_;
      if (tolerance < diff) return false;
      if (std::abs(diff) < convergence) return true;
      residual_ = new_residual;
      count++;
      if (iterations < count) return false;
    }
  }

  template <typename FloatType>
  af::shared<mat3<FloatType> >
  wang_snoeyink<FloatType>::rotations() const
  {
    af::shared<mat3<FloatType> > result;
    for (std::size_t i = 0; i < qs_.size(); i++) {
      result.push_back(quaternion_to_rotmat(qs_[i]));
    }
    return result;
  }

  template <typename FloatType>
  af::shared<vec3<FloatType> >
  wang_snoeyink<FloatType>::translations() const
  {
    af::shared<vec3<FloatType> > result;
    for (std::size_t i = 0; i < qs_.size(); i++) {
      result.push_back(
        -(quaternion_to_rotmat(qs_[i]) * centroids_[i]) + origins_[i]);
    }
    return result;
  }

  template <typename FloatType>
  std::vector<af::shared<vec3<FloatType> > >
  wang_snoeyink<FloatType>::transformed_sites() const
  {
    af::shared<mat3<FloatType> > r = rotations();
    af::shared<vec3<FloatType> > t = translations();
    std::vector<af::shared<vec3<FloatType> > > result(site_sets_.size());
    for (std::size_t i = 0; i < site_sets_.size(); i++) {
      result[i].reserve(site_sets_[i].size());
      for (std::size_t k = 0; k < site_sets_[i].size(); k++) {
        result[i].push_back(r[i] * site_sets_[i][k] + t[i]);
      }
    }
    return result;
  }

  /* The sites absent are set to zero in transformed, as set_selected does
     in multiple_superposition.py.
   */
  template <typename FloatType>
  af::shared<vec3<FloatType> >
  wang_snoeyink<FloatType>::average_of(
    std::vector<af::shared<vec3<FloatType> > >& transformed) const
  {
    for (std::size_t i = 0; i < transformed.size(); i++) {
      for (std::size_t k = 0; k < norms_.size(); k++) {
        if (!selections_[i][k]) transformed[i][k] = vec3<FloatType>(0, 0, 0);
      }
    }
    af::shared<vec3<FloatType> > result(transformed[0].begin(), transformed[0].end());
    for (std::size_t i = 1; i < transformed.size(); i++) {
      for (std::size_t k = 0; k < norms_.size(); k++) {
        result[k] += transformed[i][k];
      }
    }
    for (std::size_t k = 0; k < norms_.size(); k++) {
      result[k] = result[k] / norms_[k];
    }
    return result;
  }

  template <typename FloatType>
  af::shared<vec3<FloatType> >
  wang_snoeyink<FloatType>::average_structure() const
  {
    std::vector<af::shared<vec3<FloatType> > > transformed = transformed_sites();
    return average_of(transformed);
  }

  template <typename FloatType>
  af::shared<FloatType>
  wang_snoeyink<FloatType>::distance_squares_from_average_structure() const
  {
    std::vector<af::shared<vec3<FloatType> > > transformed = transformed_sites();
    af::shared<vec3<FloatType> > average = average_of(transformed);
    af::shared<FloatType> result(norms_.size());
    for (std::size_t k = 0; k < norms_.size(); k++) {
      for (std::size_t i = 0; i < transformed.size(); i++) {
        vec3<FloatType> d = transformed[i][k] - average[k];
        FloatType square = static_cast<FloatType>(selections_[i][k] ? 1 : 0) * (d * d);
        result[k] = (i == 0 ? square : result[k] + square);
      }
      result[k] = result[k] / (norms_[k] - 1);
    }
    return result;
  }

  template <typename FloatType>
  af::shared<FloatType>
  wang_snoeyink<FloatType>::rmsds(
    std::vector<af::shared<FloatType> > const& weights) const
  {
    std::vector<af::shared<vec3<FloatType> > > transformed = transformed_sites();
    std::size_t m = norms_.size();
    FloatType norm = 1 / static_cast<FloatType>(transformed.size() - 1);
    af::shared<FloatType> result;
    for (std::size_t l = 0; l < transformed.size(); l++) {
      FloatType total = 0;
      for (std::size_t r = 0; r < transformed.size(); r++) {
        af::shared<FloatType> squares(m);
        af::shared<FloatType> both(m);
        for (std::size_t k = 0; k < m; k++) {
          vec3<FloatType> d = transformed[l][k] - transformed[r][k];
          squares[k] = d * d;
          both[k] = weights[l][k] * weights[r][k];
        }
        total += af::mean_weighted(squares.const_ref(), both.const_ref());
      }
      result.push_back(std::sqrt(norm * total));
    }
    return result;
  }

  template <typename FloatType>
  af::shared<FloatType>
  wang_snoeyink<FloatType>::weighted_rmsds() const
  {
    return rmsds(weights_);
  }

  template <typename FloatType>
  af::shared<FloatType>
  wang_snoeyink<FloatType>::unweighted_rmsds() const
  {
    std::vector<af::shared<FloatType> > present(selections_.size());
    for (std::size_t i = 0; i < selections_.size(); i++) {
      for (std::size_t k = 0; k < selections_[i].size(); k++) {
        present[i].push_back(selections_[i][k] ? 1 : 0);
      }
    }
    return rmsds(present);
  }

  //! Unit weights.
  template <typename FloatType=double>
  struct unit_weight_scheme
  {
    af::shared<FloatType>
    for_difference_squares(af::const_ref<FloatType> const& squares) const
    {
      return af::shared<FloatType>(squares.size(), 1);
    }
  };

  //! Robust-resistant weights, (1 - d^2/c^2)^2 within the critical value c and 0 beyond.
  template <typename FloatType=double>
  struct robust_resistant_weight_scheme
  {
    FloatType critical_value_square;

    robust_resistant_weight_scheme(FloatType critical_value_square_)
    :
      critical_value_square(critical_value_square_)
    {}

    af::shared<FloatType>
    for_difference_squares(af::const_ref<FloatType> const& squares) const
    {
      af::shared<FloatType> result(squares.size());
      for (std::size_t k = 0; k < squares.size(); k++) {
        FloatType w = 1 - squares[k] / critical_value_square;
        if (w < 0) w = 0;
        result[k] = w * w;
      }
      return result;
    }
  };

}}} // namespace scitbx::math::multiple_superposition

#endif // SCITBX_MATH_MULTIPLE_SUPERPOSITION_H
