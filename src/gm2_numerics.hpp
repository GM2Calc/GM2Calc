// ====================================================================
// This file is part of FlexibleSUSY.
//
// FlexibleSUSY is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published
// by the Free Software Foundation, either version 3 of the License,
// or (at your option) any later version.
//
// FlexibleSUSY is distributed in the hope that it will be useful, but
// WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
// General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with FlexibleSUSY.  If not, see
// <http://www.gnu.org/licenses/>.
// ====================================================================

/**
 * @file gm2_numerics.hpp
 * @brief Numerical helper functions (powers, signs, comparison of
 * floating-point numbers).
 */

#ifndef GM2_NUMERICS_HPP
#define GM2_NUMERICS_HPP

#include <cmath>
#include <complex>
#include <initializer_list>
#include <limits>

namespace gm2calc {

/// returns number squared
template <typename T> T sqr(T x) noexcept { return x*x; }

/// returns number to the third power
template <typename T> T cube(T x) noexcept { return x*x*x; }

/// returns number to the third power
template <typename T> T pow3(T x) noexcept { return cube(x); }

/// returns number to the 4th power
template <typename T> T pow4(T x) noexcept { return sqr(sqr(x)); }

/// returns square root of absolute of number
double abs_sqrt(double) noexcept;

/// returns sign of real number
int sign(double) noexcept;

/// returns square root of absolute of number, times sign
double signed_abs_sqrt(double) noexcept;

/// returns square of number, times sign
double signed_sqr(double) noexcept;

template <typename T>
bool is_zero(T a, T eps) noexcept
{
   return std::fabs(a) < eps;
}

template <typename T>
bool is_equal(T a, T b, T eps) noexcept
{
   return is_zero(a - b, eps);
}

template <typename T>
bool is_equal_rel(T a, T b, T eps) noexcept
{
   const T max = std::max(std::abs(a), std::abs(b));
   return is_zero(a - b, eps*(1.0 + max));
}

/// removable singularity of a formula
struct Removable_point {
   double x0{}; ///< position of the removable singularity
   double dx{}; ///< step size for the interpolation around x0
};

/**
 * Evaluates f(x) for x close to x0, where f is analytic, but the
 * formula used to calculate f is numerically unstable (e.g. a
 * removable singularity at x0).  The function f is interpolated by a
 * cubic polynomial through the points x0 + k*dx with k = -2, -1, 1, 2.
 */
template <typename F>
double interpolate_cubic(const F& f, double x, double x0, double dx) noexcept
{
   const double t = (x - x0)/dx;
   const double tk[4] = {-2, -1, 1, 2};
   double res = 0;

   for (int i = 0; i < 4; ++i) {
      double li = 1; // Lagrange basis polynomial
      for (int j = 0; j < 4; ++j) {
         if (j != i) {
            li *= (t - tk[j])/(tk[i] - tk[j]);
         }
      }
      res += li*f(x0 + tk[i]*dx);
   }

   return res;
}

/**
 * Returns f(x), where f is analytic, but the formula used to
 * calculate f has removable singularities at the given points.  If
 * |x - x0| < dx for one of these points, f(x) is calculated using
 * interpolate_cubic() with the step size dx.
 *
 * @note The step size dx must be chosen such that the formula is
 * numerically stable at the interpolation points x0 +- dx, x0 +- 2 dx,
 * while the interpolation error is still negligible.
 */
template <typename F>
double eval_removable(const F& f, double x, std::initializer_list<Removable_point> points) noexcept
{
   for (const auto& p: points) {
      // interpolation points must be positive
      if (p.dx > 0 && p.x0 > 2*p.dx && std::abs(x - p.x0) < p.dx) {
         return interpolate_cubic(f, x, p.x0, p.dx);
      }
   }
   return f(x);
}

} // namespace gm2calc

#endif
