#ifndef SCITBX_MATH_BESSEL_BOOST_H
#define SCITBX_MATH_BESSEL_BOOST_H

#include <cmath>
#include <scitbx/array_family/shared.h>
#include <boost/math/special_functions/bessel.hpp>

namespace scitbx { namespace math { namespace bessel {
  template <typename FloatType>
  FloatType
  spherical_bessel(int const& l, FloatType const& x)
  {
    using boost::math::sph_bessel;
    return( sph_bessel(l,x) );
  }

  template <typename FloatType>
  scitbx::af::shared< FloatType >
  spherical_bessel_array(int const& l, scitbx::af::shared< FloatType >const& x)
  {
    using boost::math::sph_bessel;
    scitbx::af::shared< FloatType > result;
    for (int ii=0;ii<x.size();ii++){
      result.push_back( spherical_bessel( l, x[ii] ) );
    }
    return( result );
  }

  template <typename FloatType>
  FloatType
  bessel_J(int const& l, FloatType const& x)
  {
    using boost::math::cyl_bessel_j;
    return( cyl_bessel_j(l,x) );
  }

  template <typename FloatType>
  scitbx::af::shared< FloatType >
  bessel_J_array(int const& l, scitbx::af::shared< FloatType >const& x)
  {
    using boost::math::cyl_bessel_j;
    scitbx::af::shared< FloatType > result;
    for (int ii=0;ii<x.size();ii++){
      result.push_back( cyl_bessel_j( l, x[ii] ) );
    }
    return( result );
  }

  template <typename FloatType>
  scitbx::af::shared< FloatType >
  bessel_J_zeroes(FloatType const& l, int const& n)
  {
    using boost::math::cyl_bessel_j_zero;
    scitbx::af::shared<FloatType> result;
    for (int ii=1;ii<=n;ii++){
      result.push_back( cyl_bessel_j_zero(l,ii) );
    }
    return result;
  }

  template <typename FloatType>
  scitbx::af::shared< FloatType >
  sph_bessel_j_zeroes(FloatType const& l, int const& n)
  {
    FloatType eps=1e-4;
    using boost::math::cyl_bessel_j_zero;
    scitbx::af::shared<FloatType> result;
    if (std::abs(l-0.0)<eps) {
      for (int ii=1;ii<=n;ii++){
        result.push_back(ii*3.14159265359);
      }
    } else {
      for (int ii=1;ii<=n;ii++){
        result.push_back( cyl_bessel_j_zero(l+0.5,ii) );
      }
    }
    return result;
  }

}}} // namespace scitbx::math::bessel

#endif // SCITBX_MATH_BESSEL_BOOST_H
