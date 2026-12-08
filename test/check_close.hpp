// ====================================================================
// This file is part of GM2Calc.
//
// GM2Calc is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published
// by the Free Software Foundation, either version 3 of the License,
// or (at your option) any later version.
//
// GM2Calc is distributed in the hope that it will be useful, but
// WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
// General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with GM2Calc.  If not, see
// <http://www.gnu.org/licenses/>.
// ====================================================================

#ifndef GM2_TEST_CHECK_CLOSE_HPP
#define GM2_TEST_CHECK_CLOSE_HPP

/**
 * @file check_close.hpp
 * @brief Checks for approximate equality of floating-point numbers.
 *
 * CHECK_CLOSE(a,b,eps) checks the relative deviation
 * |a - b| <= eps*max(|a|,|b|).  Note: doctest::Approx is not used,
 * because it checks |a - b| < eps*(1 + max(|a|,|b|)), which is an
 * absolute check for |a|, |b| << 1 (such as a_mu).
 *
 * CHECK_CLOSE_ABS(a,b,eps) checks the absolute deviation |a - b| <= eps.
 * It should be used only where a relative check is not meaningful,
 * e.g. close to zeros of a function.
 *
 * CHECK_CLOSE_REL_ABS(a,b,eps_rel,eps_abs) accepts a relative deviation
 * up to eps_rel or an absolute deviation up to eps_abs, e.g. for
 * functions with zeros.
 */

#include "doctest.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <sstream>
#include <string>

namespace gm2calc {
namespace test {

/// returns true if |a - b| <= eps*max(|a|,|b|) (false for NaN)
inline bool is_close_rel(double a, double b, double eps) noexcept
{
   if (a == b) {
      return true;
   }
   return std::abs(a - b) <= eps*std::max(std::abs(a), std::abs(b));
}

/// returns true if |a - b| <= eps (false for NaN)
inline bool is_close_abs(double a, double b, double eps) noexcept
{
   return a == b || std::abs(a - b) <= eps;
}

/// returns description of the deviation between a and b
inline std::string describe_deviation(double a, double b, double eps, bool relative)
{
   std::ostringstream ostr;
   ostr.precision(std::numeric_limits<double>::max_digits10);
   ostr << a << " vs. " << b << ": " << (relative ? "rel." : "abs.")
        << " deviation " << std::abs(a - b)/(relative ? std::max(std::abs(a), std::abs(b)) : 1.0)
        << " > " << eps;
   return ostr.str();
}

} // namespace test
} // namespace gm2calc

#define CHECK_CLOSE(a,b,eps)                                               \
   do {                                                                    \
      const double gm2_check_a_ = (a);                                     \
      const double gm2_check_b_ = (b);                                     \
      const double gm2_check_eps_ = (eps);                                 \
      CHECK_MESSAGE(gm2calc::test::is_close_rel(gm2_check_a_, gm2_check_b_, gm2_check_eps_), \
                    gm2calc::test::describe_deviation(gm2_check_a_, gm2_check_b_, gm2_check_eps_, true)); \
   } while (0)

#define CHECK_CLOSE_ABS(a,b,eps)                                           \
   do {                                                                    \
      const double gm2_check_a_ = (a);                                     \
      const double gm2_check_b_ = (b);                                     \
      const double gm2_check_eps_ = (eps);                                 \
      CHECK_MESSAGE(gm2calc::test::is_close_abs(gm2_check_a_, gm2_check_b_, gm2_check_eps_), \
                    gm2calc::test::describe_deviation(gm2_check_a_, gm2_check_b_, gm2_check_eps_, false)); \
   } while (0)

#define CHECK_CLOSE_REL_ABS(a,b,eps_rel,eps_abs)                           \
   do {                                                                    \
      const double gm2_check_a_ = (a);                                     \
      const double gm2_check_b_ = (b);                                     \
      const double gm2_check_eps_rel_ = (eps_rel);                         \
      const double gm2_check_eps_abs_ = (eps_abs);                         \
      const bool gm2_check_ok_ =                                           \
         gm2calc::test::is_close_rel(gm2_check_a_, gm2_check_b_, gm2_check_eps_rel_) || \
         gm2calc::test::is_close_abs(gm2_check_a_, gm2_check_b_, gm2_check_eps_abs_); \
      CHECK_MESSAGE(gm2_check_ok_,                                         \
                    (gm2calc::test::describe_deviation(gm2_check_a_, gm2_check_b_, gm2_check_eps_rel_, true) + \
                     " and " + gm2calc::test::describe_deviation(gm2_check_a_, gm2_check_b_, gm2_check_eps_abs_, false))); \
   } while (0)

#endif
