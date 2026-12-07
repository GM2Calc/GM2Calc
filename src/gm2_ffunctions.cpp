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

#include "gm2_ffunctions.hpp"
#include "gm2_dilog.hpp"
#include "gm2_log.hpp"
#include "gm2_numerics.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <tuple>

namespace gm2calc {

namespace {
   constexpr double eps = 10.0*std::numeric_limits<double>::epsilon();

   void sort(double& x, double& y) noexcept
   {
      if (x > y) { std::swap(x, y); }
   }

   void sort(double& x, double& y, double& z) noexcept
   {
      if (x > y) { std::swap(x, y); }
      if (y > z) { std::swap(y, z); }
      if (x > y) { std::swap(x, y); }
   }

   /// calculates phi(xd, xu, 1)/y with y = (xu - xd)^2 - 2*(xu + xd) + 1
   double phi_over_y_impl(double xu, double xd) noexcept
   {
      const double y = sqr(xu - xd) - 2*(xu + xd) + 1;
      const double phi = Phi(xd, xu, 1);

      return phi/y;
   }

   /// calculates phi(xd, xu, 1)/y with y = (xu - xd)^2 - 2*(xu + xd) + 1,
   /// properly handle the removable singularities at y = 0, i.e. at
   /// xu = (1 +- sqrt(xd))^2
   double phi_over_y(double xu, double xd) noexcept
   {
      const double sqrtxd = std::sqrt(xd);
      const double xp = sqr(1 + sqrtxd);
      const double xm = sqr(1 - sqrtxd);

      // step size relative to the distance between the two
      // singularities, but at most relative to the position of the
      // singularity
      return eval_removable([xd] (double x) { return phi_over_y_impl(x, xd); },
                            xu, {{xp, 1e-4*std::min(xp, 4*sqrtxd)},
                                 {xm, 1e-4*std::min(xm, 4*sqrtxd)}});
   }

   /// lambda^2(u,v)
   double lambda_2(double u, double v) noexcept
   {
      return sqr(1 - u - v) - 4*u*v;
   }

   /**
    * Returns (x, y) = (0.5*(1 - lambda + u - v), 0.5*(1 - lambda - u + v))
    * for u <= 1, v <= 1, lambda^2(u,v) > 0.
    *
    * Uses (1 + u - v - lambda)*(1 + u - v + lambda) = 4*u and
    * (1 - u + v - lambda)*(1 - u + v + lambda) = 4*v to avoid the
    * cancellation in the numerators for small u or v.  The
    * denominators are positive for u <= 1 and v <= 1.
    */
   std::tuple<double,double> luv(double lambda, double u, double v) noexcept
   {
      return std::make_tuple(2*u/(1 + u - v + lambda),
                              2*v/(1 - u + v + lambda));
   }

   /// u < 1 && v < 1, lambda^2(u,v) > 0; note: phi_pos(u,v) = phi_pos(v,u)
   double phi_pos(double u, double v) noexcept
   {
      if (is_equal_rel(u, 1.0, eps) && is_equal_rel(v, 1.0, eps)) {
         return 2.343907238689459;
      }

      const double pi23 = 3.2898681336964529; // Pi^2/3
      const auto lambda = std::sqrt(lambda_2(u,v));

      if (is_equal_rel(u, v, eps)) {
         // x = (1 - lambda)/2, computed w/o cancellation
         const double x = 2*u/(1 + lambda);

         return (- sqr(std::log(u)) + 2*sqr(std::log(x))
                 - 4*dilog(x) + pi23)/lambda;
      }

      double x = 0, y = 0;
      std::tie(x, y) = luv(lambda, u, v);

      return (- std::log(u)*std::log(v) + 2*std::log(x)*std::log(y)
              - 2*dilog(x) - 2*dilog(y) + pi23)/lambda;
   }

   /// clausen_2(2*acos(x))
   double cl2acos(double x) noexcept
   {
      return clausen_2(2*std::acos(x));
   }

   /// lambda^2(u,v) < 0, u = 1
   double phi_neg_1v(double v) noexcept
   {
      return 2*(cl2acos(1 - 0.5*v) + 2*cl2acos(0.5*std::sqrt(v)));
   }

   /// lambda^2(u,v) < 0; note: phi_neg(u,v) = phi_neg(v,u)
   double phi_neg(double u, double v) noexcept
   {
      if (is_equal_rel(u, 1.0, eps) && is_equal_rel(v, 1.0, eps)) {
         // -I/9 (Pi^2 - 36 PolyLog[2, (1 - I Sqrt[3])/2])/Sqrt[3]
         return 2.343907238689459;
      }

      const auto lambda = std::sqrt(-lambda_2(u,v));

      if (is_equal_rel(u, v, eps)) {
         return 4*clausen_2(2*std::asin(std::sqrt(0.25/u)))/lambda;
      }

      if (is_equal_rel(u, 1.0, eps)) {
         return phi_neg_1v(v)/lambda;
      }

      if (is_equal_rel(v, 1.0, eps)) {
         return phi_neg_1v(u)/lambda;
      }

      const auto sqrtu = std::sqrt(u);
      const auto sqrtv = std::sqrt(v);

      return 2*(+ cl2acos(0.5*(1 + u - v)/sqrtu)
                + cl2acos(0.5*(1 - u + v)/sqrtv)
                + cl2acos(0.5*(-1 + u + v)/(sqrtu*sqrtv)))/lambda;
   }

   /**
    * Phi(u,v) with u = x/z, v = y/z.
    *
    * The following identities hold:
    * Phi(u,v) = Phi(v,u) = Phi(1/u,v/u)/u = Phi(1/v,u/v)/v
    */
   double phi_uv(double u, double v) noexcept
   {
      const auto lambda = lambda_2(u,v);

      if (is_zero(lambda, eps)) {
         // phi_uv is always multiplied by lambda.  So, in order to
         // avoid nans if lambda == 0, we simply return 0
         return 0.0;
      }

      if (lambda > 0.) {
         if (u <= 1 && v <= 1) {
            return phi_pos(u,v);
         }
         const auto vou = v/u;
         if (u >= 1 && vou <= 1) {
            const auto oou = 1/u;
            return phi_pos(oou,vou)*oou;
         }
         // v >= 1 && u/v <= 1
         const auto oov = 1/v;
         return phi_pos(oov,1/vou)*oov;
      }

      return phi_neg(u,v);
   }

} // anonymous namespace

double F1C(double x) noexcept {
   if (is_zero(x, eps)) {
      return 4.0;
   }

   const double d = x - 1.0;

   if (is_equal_rel(x, 1.0, 0.03)) {
      return 1.0 + d*(-0.6 + d*(0.4 + d*(-2.0/7.0
         + d*(3.0/14.0 + d*(-1.0/6.0
         + 2.0/15.0*d)))));
   }

   return 2.0/pow4(d)*(2.0 + x*(3.0 + 6.0*std::log(x) + x*(-6.0 + x)));
}

double F2C(double x) noexcept {
   // Note: F2C(x) diverges logarithmically for x -> 0.  Where x can
   // be zero, the callers multiply F2C(x) by a factor proportional to
   // sqrt(x) (a fermion mass), so that the product vanishes for
   // x -> 0.  For this reason 0 is returned for x == 0.
   if (is_zero(x, eps)) {
      return 0.0;
   }

   if (is_equal_rel(x, 1.0, 0.03)) {
      const double d = x - 1.0;

      return 1.0 + d*(-0.75 + d*(0.6 + d*(-0.5 + d*(3.0/7.0
         + d*(-0.375 + 1.0/3.0*d)))));
   }

   return 3.0/(2.0*pow3(1.0 - x))*(-3.0 - 2.0*std::log(x) + x*(4.0 - x));
}

double F3C(double x) noexcept {
   // F3C(x) diverges logarithmically for x -> 0
   if (is_zero(x, eps)) {
      return -std::numeric_limits<double>::infinity();
   }

   const double d = x - 1.0;

   if (is_equal_rel(x, 1.0, 0.03)) {
      return 1.0
         + d*(1059.0/1175.0
         + d*(-4313.0/3525.0
         + d*(70701.0/57575.0
         + d*(-265541.0/230300.0
         + d*(+48919.0/46060.0
         - 80755.0/82908.0*d)))));
   }

   const double lx = std::log(x);
   const double x2 = sqr(x);

   return 4.0/(141.0*pow4(d)) * (
      + (1.0 - x) * (151.0 * x2 - 335.0 * x + 592.0)
      + 6.0 * (21.0 * pow3(x) - 108.0 * x2 - 93.0 * x + 50.0) * lx
      - 54.0 * x * (x2 - 2.0 * x - 2.0) * sqr(lx)
      - 108.0 * x * (x2 - 2.0 * x + 12.0) * dilog(1.0 - x)
      );
}

double F4C(double x) noexcept {
   // Note: F4C(x) diverges logarithmically for x -> 0.  Where x can
   // be zero, the callers multiply F4C(x) by a factor proportional to
   // sqrt(x) (a fermion mass), so that the product vanishes for
   // x -> 0.  For this reason 0 is returned for x == 0.
   if (is_zero(x, eps)) {
      return 0.0;
   }

   if (is_equal_rel(x, 1.0, 0.03)) {
      const double d = x - 1.0;

      return 1.0
         + d*(-45.0/122.0
         + d*(941.0/6100.0
         + d*(-17.0/305.0
         + d*(+282.0/74725.0
         + d*(+177.0/6832.0 - 47021.0/1076040.0*d)))));
   }

   const double lx = std::log(x);
   const double x2 = sqr(x);

   return -9.0/(122.0 * pow3(1.0 - x)) * (
      + 8.0 * (x2 - 3.0 * x + 2.0)
      + (11.0 * x2 - 40.0 * x + 5.0) * lx
      - 2.0 * (x2 - 2.0 * x - 2.0) * sqr(lx)
      - 4.0 * (x2 - 2.0 * x + 9.0) * dilog(1.0 - x)
      );
}

double F1N(double x) noexcept {
   if (is_zero(x, eps)) {
      return 2.0;
   }

   const double d = x - 1.0;

   if (is_equal_rel(x, 1.0, 0.03)) {
      return 1.0 + d*(-0.4 + d*(0.2 + d*(-4.0/35.0
         + d*(1.0/14.0 + d*(-1.0/21.0 + 1.0/30.0*d)))));
   }

   return 2.0/pow4(d)*(1.0 + x*(-6.0 + x*(+3.0 - 6.0 * std::log(x) + 2.0 * x)));
}

double F2N(double x) noexcept {
   if (is_zero(x, eps)) {
      return 3.0;
   }

   if (is_equal_rel(x, 1.0, 0.04)) {
      const double d = x - 1.0;

      return 1. + d*(-0.5 + d*(0.3 + d*(-0.2
         + d*(1.0/7.0 + d*(-3.0/28.0 + 1.0/12.0*d)))));
   }

   return 3.0/pow3(1.0 - x) * (1.0 + x*(2.0 * std::log(x) - x));
}

double F3N(double x) noexcept {
   if (is_zero(x, eps)) {
      return 8.0/105.0;
   }

   const double d = x - 1.0;

   if (is_equal_rel(x, 1.0, 0.03)) {
      return 1.0 + d*(76/875.0 + d*(-431/2625.0 + d*(5858/42875.0
         + d*(-3561/34300.0 + d*(23/294.0 - 4381/73500.0*d)))));
   }

   const double x2 = sqr(x);

   return 4.0/105.0/pow4(d) * (
      + (1.0 - x) * (-97.0 * x2 - 529.0 * x + 2.0)
      + 6.0 * x2 * (13.0 * x + 81.0) * std::log(x)
      + 108.0 * x * (7.0 * x + 4.0) * dilog(1.0 - x)
      );
}

double F4N(double x) noexcept {
   const double PI2 = 9.8696044010893586; // Pi^2

   if (is_zero(x, eps)) {
      return -3.0/4.0*(-9.0 + PI2);
   }

   if (is_equal_rel(x, 1.0, 0.03)) {
      const double d = x - 1.0;

      return 1.0 + sqr(d)*(-111.0/800.0 + d*(59.0/400.0 + d*(-129.0/980.0
         + d*(177.0/1568.0 - 775.0/8064.0*d))));
   }

   return -2.25/pow3(1.0 - x) * (
      + (x + 3.0) * (x * std::log(x) + x - 1.0)
      + (6.0 * x + 2.0) * dilog(1.0 - x)
      );
}

namespace {

/// number of Taylor coefficients of G3(1 + d) and G4(1 + d)
constexpr std::size_t N_TAYLOR = 64;

/// Taylor coefficients c(n) = (-1)^n/(n + 3) of G3(1 + d) = sum_n c(n) d^n
const double G3_COEFFS[N_TAYLOR] = {
   +0.33333333333333331 , -0.25                , +0.20000000000000001 , -0.16666666666666666 ,
   +0.14285714285714285 , -0.125               , +0.1111111111111111  , -0.10000000000000001 ,
   +0.090909090909090912, -0.083333333333333329, +0.076923076923076927, -0.071428571428571425,
   +0.066666666666666666, -0.0625              , +0.058823529411764705, -0.055555555555555552,
   +0.052631578947368418, -0.050000000000000003, +0.047619047619047616, -0.045454545454545456,
   +0.043478260869565216, -0.041666666666666664, +0.040000000000000001, -0.038461538461538464,
   +0.037037037037037035, -0.035714285714285712, +0.034482758620689655, -0.033333333333333333,
   +0.032258064516129031, -0.03125             , +0.030303030303030304, -0.029411764705882353,
   +0.028571428571428571, -0.027777777777777776, +0.027027027027027029, -0.026315789473684209,
   +0.02564102564102564 , -0.025000000000000001, +0.024390243902439025, -0.023809523809523808,
   +0.023255813953488372, -0.022727272727272728, +0.022222222222222223, -0.021739130434782608,
   +0.021276595744680851, -0.020833333333333332, +0.020408163265306121, -0.02                ,
   +0.019607843137254902, -0.019230769230769232, +0.018867924528301886, -0.018518518518518517,
   +0.018181818181818181, -0.017857142857142856, +0.017543859649122806, -0.017241379310344827,
   +0.016949152542372881, -0.016666666666666666, +0.016393442622950821, -0.016129032258064516,
   +0.015873015873015872, -0.015625            , +0.015384615384615385, -0.015151515151515152
};

/// Taylor coefficients c(n) = (-1)^n/((n + 2)(n + 3)) of G4(1 + d) = sum_n c(n) d^n
const double G4_COEFFS[N_TAYLOR] = {
   +0.16666666666666666   , -0.083333333333333329  , +0.050000000000000003  , -0.033333333333333333  ,
   +0.023809523809523808  , -0.017857142857142856  , +0.013888888888888888  , -0.011111111111111112  ,
   +0.0090909090909090905 , -0.007575757575757576  , +0.00641025641025641   , -0.0054945054945054949 ,
   +0.0047619047619047623 , -0.0041666666666666666 , +0.0036764705882352941 , -0.0032679738562091504 ,
   +0.0029239766081871343 , -0.002631578947368421  , +0.0023809523809523812 , -0.0021645021645021645 ,
   +0.001976284584980237  , -0.0018115942028985507 , +0.0016666666666666668 , -0.0015384615384615385 ,
   +0.0014245014245014246 , -0.0013227513227513227 , +0.0012315270935960591 , -0.0011494252873563218 ,
   +0.0010752688172043011 , -0.0010080645161290322 , +0.000946969696969697  , -0.00089126559714795004,
   +0.00084033613445378156, -0.00079365079365079365, +0.00075075075075075074, -0.00071123755334281653,
   +0.00067476383265856947, -0.00064102564102564103, +0.00060975609756097561, -0.00058072009291521487,
   +0.00055370985603543741, -0.00052854122621564484, +0.00050505050505050505, -0.00048309178743961351,
   +0.00046253469010175765, -0.00044326241134751772, +0.00042517006802721087, -0.00040816326530612246,
   +0.00039215686274509802, -0.00037707390648567121, +0.00036284470246734398, -0.00034940600978336826,
   +0.00033670033670033672, -0.00032467532467532468, +0.00031328320802005011, -0.00030248033877797946,
   +0.00029222676797194621, -0.0002824858757062147 , +0.00027322404371584699, -0.00026441036488630354,
   +0.00025601638504864311, -0.000248015873015873  , +0.0002403846153846154 , -0.0002331002331002331
};

/**
 * Returns the sum
 *
 *    sum_{n>=1} c(n) S(n)  with  S(n) = (a^n - b^n)/(a - b)
 *
 * for |a| < 1/2 and |b| < 1/2, where S(n) = sum_{k=0}^{n-1} a^k b^(n-1-k)
 * is calculated without cancellations by the recursion
 * S(n) = b*S(n-1) + a^(n-1).  If G(1 + d) = sum_{n>=0} c(n) d^n,
 * the result is the divided difference (G(1 + a) - G(1 + b))/(a - b).
 *
 * @note For |a|, |b| < 1/2 and |c(n)| <= 1/(n + 3) the neglected
 * terms n >= N_TAYLOR are below 1e-18.
 */
double divided_difference_series(double a, double b, const double (&c)[N_TAYLOR]) noexcept
{
   const double r = std::max(std::abs(a), std::abs(b));
   double S = 1, an = 1, sum = c[1], bound = 1;

   for (std::size_t n = 2; n < N_TAYLOR; ++n) {
      an *= a;            // a^(n-1)
      S = b*S + an;       // S(n)
      bound *= r;         // r^(n-1) >= |S(n)|/n
      sum += c[n]*S;
      if (n*bound <= 0.1*std::numeric_limits<double>::epsilon()*std::abs(sum)) {
         break;
      }
   }

   return sum;
}

/// returns G(1 + d) = sum_n c(n) d^n for |d| < 1/2
double series_at_1(double d, const double (&c)[N_TAYLOR]) noexcept
{
   double dn = 1, sum = c[0];

   for (std::size_t n = 1; n < N_TAYLOR; ++n) {
      dn *= d;
      const double term = c[n]*dn;
      sum += term;
      if (std::abs(term) <= 0.1*std::numeric_limits<double>::epsilon()*std::abs(sum)) {
         break;
      }
   }

   return sum;
}

/// returns log(y/x)/(y - x) for x > 0 and y > 0, stable for y ~ x
double log_ratio_over_diff(double x, double y) noexcept
{
   const double z = (y - x)/x;
   if (z == 0) {
      return 1/x;
   }
   return std::log1p(z)/(y - x);
}

/// Fa(x,y) and Fb(x,y) use the Taylor series of G3 and G4 for |x - 1| < 0.5
constexpr double SERIES_WINDOW = 0.5;

/// Fa(x,y) and Fb(x,y) use the analytic divided differences for |x - 1| > 0.4
constexpr double DIVIDED_DIFFERENCE_WINDOW = 0.4;

} // anonymous namespace

/**
 * Calculates Fb(x,y) = -(G4(x) - G4(y))/(x - y).
 *
 * For x ~ y the divided difference is calculated analytically, using
 *
 *    G4(x) = (x + 1)/(2 a^2) - log(x)/a^2 - log(x)/a^3,  a = x - 1,
 *
 * such that the factor (x - y) cancels exactly.  For x ~ 1 and y ~ 1
 * the Taylor series of G4 around 1 is used.
 */
double Fb(double x, double y) noexcept {
   if (x < 0 || y < 0) {
      ERROR("Fb: x and y must not be negative!");
      return std::numeric_limits<double>::quiet_NaN();
   }

   sort(x, y);

   if (is_zero(y, eps)) {
      return 0;
   }

   const double a = x - 1;
   const double b = y - 1;

   if (std::abs(a) < SERIES_WINDOW && std::abs(b) < SERIES_WINDOW) {
      return -divided_difference_series(a, b, G4_COEFFS);
   }

   if (x > 0 && std::abs(a) > DIVIDED_DIFFERENCE_WINDOW && std::abs(b) > DIVIDED_DIFFERENCE_WINDOW) {
      const double a2 = sqr(a), b2 = sqr(b), a2b2 = a2*b2;
      const double lx = std::log(x);
      const double L = log_ratio_over_diff(x, y);
      // divided differences of (x + 1)/a^2 and log(x)/a^2 + log(x)/a^3,
      // where L/b^2 + L/b^3 = y*L/b^3 avoids a cancellation for x -> 0
      const double dd_rat = -(a*b + 2*(a + b))/a2b2;
      const double dd_log = y*L/(b2*b) - lx*((a + b)*a*b + a2 + a*b + b2)/(a2b2*a*b);
      return -(0.5*dd_rat - dd_log);
   }

   // |x - y| > 0.1 or x == 0
   return (G4(y) - G4(x))/(x - y);
}

/**
 * Calculates Fa(x,y) = -(G3(x) - G3(y))/(x - y).
 *
 * For x ~ y the divided difference is calculated analytically, using
 *
 *    G3(x) = (x - 3)/(2 a^2) + log(x)/a^3,  a = x - 1,
 *
 * such that the factor (x - y) cancels exactly.  For x ~ 1 and y ~ 1
 * the Taylor series of G3 around 1 is used.
 */
double Fa(double x, double y) noexcept {
   if (x < 0 || y < 0) {
      ERROR("Fa: x and y must not be negative!");
      return std::numeric_limits<double>::quiet_NaN();
   }

   sort(x, y);

   if (is_zero(y, eps)) {
      return 0;
   }

   const double a = x - 1;
   const double b = y - 1;

   if (std::abs(a) < SERIES_WINDOW && std::abs(b) < SERIES_WINDOW) {
      return -divided_difference_series(a, b, G3_COEFFS);
   }

   if (x > 0 && std::abs(a) > DIVIDED_DIFFERENCE_WINDOW && std::abs(b) > DIVIDED_DIFFERENCE_WINDOW) {
      const double a2 = sqr(a), b2 = sqr(b), a2b2 = a2*b2;
      const double lx = std::log(x);
      const double L = log_ratio_over_diff(x, y);
      // divided differences of (x - 3)/a^2 and log(x)/a^3
      const double dd_rat = -(a*b - 2*(a + b))/a2b2;
      const double dd_log3 = L/(b2*b) - lx*(a2 + a*b + b2)/(a2b2*a*b);
      return -(0.5*dd_rat + dd_log3);
   }

   // |x - y| > 0.1 or x == 0
   return (G3(y) - G3(x))/(x - y);
}

double G3(double x) noexcept {
   if (std::abs(x - 1) < 0.25) {
      return series_at_1(x - 1, G3_COEFFS);
   }

   return ((x - 1)*(x - 3) + 2*std::log(x))/(2*pow3(x - 1));
}

double G4(double x) noexcept {
   if (x == 0) {
      return 0.5; // avoid 0*log(0)
   }

   if (std::abs(x - 1) < 0.25) {
      return series_at_1(x - 1, G4_COEFFS);
   }

   return ((x - 1)*(x + 1) - 2*x*std::log(x))/(2*pow3(x - 1));
}

namespace {

/// Ixy(0,y), squared arguments, y != 0
double I0y(double y) noexcept {
   if (is_equal_rel(y, 1.0, eps)) {
      const double d = y - 1;
      return 1 + d*(-0.5 + 1./3*d);
   }

   return std::log(y)/(y - 1);
}

/// I(x,y), squared arguments, x == 1, y != 0
double I1y(double x, double y) noexcept {
   const double dy = y - 1;
   const double dy2 = sqr(dy);
   const double dx = (x - 1)/dy2;
   const double y2 = sqr(y);
   const double yly = y*std::log(y);

   return (1 - y + yly)/dy2
      + dx*(0.5 - 0.5*y2 + yly)/dy
      + sqr(dx)*(1./3 + 0.5*y + yly + y2*(1./6*y - 1));
}

/// I(x,y), squared arguments, x == y, x != 0, y != 0
double Ixx(double x, double y) noexcept {
   const double eps_eq = 0.0001;

   if (is_equal_rel(y, 1.0, eps_eq)) {
      const double dx = x - 1;
      const double dy = y - 1;
      const double dy2 = sqr(dy);

      return 0.5 + dx*(-1./6 + 1./12*dy - 1./20*dy2)
         + sqr(dx)*(1./12 - 1./20*dy + 1./30*dy2)
         - 1./6*dy + 1./12*dy2;
   }

   const double y2 = sqr(y);
   const double dy = y - 1;
   const double dy2 = sqr(dy);
   const double dxy = (x - y)/dy2;
   const double ly = std::log(y);

   return (dy - ly)/dy2
      + dxy*(0.5 - 0.5*y2 + y*ly)/(dy*y)
      + sqr(dxy)*(1./6 - y + y2*(0.5 + 1./3*y - ly))/y2;
}

/// I(x,y), x < y, x and y are squared arguments
double Ixy(double x, double y) noexcept {
   const double eps_eq = 0.0001;

   if (is_zero(y, eps)) {
      return 0;
   }

   if (is_zero(x, eps)) {
      return I0y(y);
   }

   if (is_equal_rel(x/y, 1.0, eps_eq)) {
      return Ixx(x, y);
   }

   if (is_equal_rel(x, 1.0, eps_eq)) {
      return I1y(x, y);
   }

   if (is_equal_rel(y, 1.0, eps_eq)) {
      return I1y(y, x);
   }

   const double lx = std::log(x);
   const double ly = std::log(y);

   return (x*(y - 1)*lx - y*(x - 1)*ly)/((x - 1)*(x - y)*(y - 1));
}

/// I(x,y,z), x, y and z are squared arguments
double Ixyz(double x, double y, double z) noexcept {
   sort(x, y, z);

   if (is_zero(z, eps)) {
      return 0;
   }

   return Ixy(x/z, y/z)/z;
}

} // anonymous namespace

double Iabc(double a, double b, double c) noexcept {
   return Ixyz(sqr(a), sqr(b), sqr(c));
}

/**
 * Calculates \f$f_{PS}(z)\f$, Eq (70) arXiv:hep-ph/0609168
 * @author Alexander Voigt
 */
double f_PS(double z) noexcept {
   if (z < 0.0) {
      ERROR("f_PS: z must not be negative!");
      return std::numeric_limits<double>::quiet_NaN();
   } else if (z == 0.0) {
      return 0.0;
   } else if (z < std::numeric_limits<double>::epsilon()) {
      const double pi23 = 3.2898681336964529; // Pi^2/3
      const double lz = std::log(z);
      return z*(pi23 + lz*lz);
   } else if (z < 0.25) {
      const double y = std::sqrt(1 - 4*z); // 0 < y < 1
      const double c = -9.8696044010893586; // -Pi^2
      const double q = (1 + y)/(1 - y);
      const double lq = std::log(q);
      return z/y*(4*dilog(1 + q) - lq*(2*std::log(z) - lq) + c);
   } else if (z == 0.25) {
      return 1.3862943611198906; // Log[4]
   }

   // z > 0.25
   const double y = std::sqrt(-1 + 4*z);
   const double theta = std::atan2(y, 2*z - 1);
   return 4*z/y*clausen_2(theta);
}

/**
 * Calculates \f$f_S(z)\f$, Eq (71) arXiv:hep-ph/0609168
 */
double f_S(double z) noexcept {
   if (z < 0.0) {
      ERROR("f_S: z must not be negative!");
      return std::numeric_limits<double>::quiet_NaN();
   } else if (z == 0.0) {
      return 0.0;
   } if (z > 1e2) {
      const double lz = std::log(z);
      const double iz = 1/z;
      return (-13./9 - 2./3*lz) + iz*(-26./150 - 15./150*lz
         + iz*(-673./22050 - 420./22050*lz + iz*(-971./158760 - 630./158760*lz)));
   }

   return (2*z - 1)*f_PS(z) - 2*z*(2 + std::log(z));
}

/**
 * Calculates \f$f_{\tilde{f}}(z)\f$, Eq (72) arXiv:hep-ph/0609168
 */
double f_sferm(double z) noexcept {
   if (z < 0.0) {
      ERROR("f_sferm: z must not be negative!");
      return std::numeric_limits<double>::quiet_NaN();
   } else if (z == 0.0) {
      return 0.0;
   }

   return 0.5*z*(2 + std::log(z) - f_PS(z));
}

namespace {

/**
 * Returns T(z) = f_CSl(z)/z - 3/4 for z > 1, using the convergent
 * series
 *
 * T(z) = sum_{n>=1} z^(-n) [log(z)/((n+1)(n+2)) + (2n+3)/((n+1)^2 (n+2)^2)]
 *
 * which avoids the large cancellations in Eq (60), arxiv:1607.06292,
 * for large z.
 */
double f_CSl_tail(double z) noexcept
{
   const double t = 1/z;
   const double lz = std::log(z);
   double tn = 1, sum = 0;

   for (int n = 1; n <= 200; n++) {
      tn *= t;
      const double n1 = n + 1, n2 = n + 2;
      const double h = 1/(n1*n2);
      const double term = tn*h*(lz + (2*n + 3)*h);
      sum += term;
      if (std::abs(term) <= std::numeric_limits<double>::epsilon()*std::abs(sum)) {
         break;
      }
   }

   return sum;
}

/**
 * Returns z^2 T'(z) = z f_CSl'(z) - f_CSl(z) = lim_{y->z} FCWl(z,y)
 * for z > 1, see f_CSl_tail().
 */
double f_CSl_deg(double z) noexcept
{
   const double t = 1/z;
   const double lz = std::log(z);
   double tn = z, sum = 0;

   for (int n = 1; n <= 200; n++) {
      tn *= t; // z^(1-n)
      const double n1 = n + 1, n2 = n + 2;
      const double h = 1/(n1*n2);
      const double term = tn*h*((1 - n*lz) - n*(2*n + 3)*h);
      sum += term;
      if (std::abs(term) <= std::numeric_limits<double>::epsilon()*std::abs(sum)) {
         break;
      }
   }

   return sum;
}

/// above this value the series f_CSl_tail() and f_CSl_deg() are used
constexpr double f_CSl_large_z = 10;

} // anonymous namespace

/**
 * Calculates Barr-Zee 2-loop function for diagram with lepton loop
 * and charged Higgs and W boson mediators, Eq (60), arxiv:1607.06292,
 * with extra global prefactor z.
 */
double f_CSl(double z) noexcept {
   if (z < 0.0) {
      ERROR("f_CSl: z must not be negative!");
      return std::numeric_limits<double>::quiet_NaN();
   } else if (z == 0) {
      return 0.0;
   }

   if (z > f_CSl_large_z) {
      return z*(0.75 + f_CSl_tail(z));
   }

   constexpr double pi26 = 1.6449340668482264;

   return z*(z + z*(z - 1)*(dilog(1 - 1/z) - pi26) + (z - 0.5)*std::log(z));
}

/**
 * Eq (61), arxiv:1607.06292, with extra global prefactor xd
 *
 * @note There is a misprint in Eq (61), arxiv:1607.06292v2: There
 * should be no Phi function in the 2nd line of (61).
 */
double f_CSd(double xu, double xd, double qu, double qd) noexcept
{
   if (xd < 0.0 || xu < 0.0) {
      ERROR("f_CSd: xu and xd must not be negative!");
      return std::numeric_limits<double>::quiet_NaN();
   } else if (xd == 0.0) {
      return 0.0;
   }

   const double s = 0.25*(qu + qd);
   const double c = sqr(xu - xd) - qu*xu + qd*xd;
   const double cbar = (xu - qu)*xu - (xd + qd)*xd;
   const double lxu = std::log(xu);
   const double lxd = std::log(xd);
   const double phiy = phi_over_y(xu, xd);

   return xd*(-(xu - xd) + (cbar - c*(xu - xd)) * phiy
              + c*(dilog(1.0 - xd/xu) - 0.5*lxu*(lxd - lxu))
              + (s + xd)*lxd + (s - xu)*lxu);
}

/// Eq (62), arxiv:1607.06292, with extra global prefactor xu
double f_CSu(double xu, double xd, double qu, double qd) noexcept
{
   if (xd < 0.0 || xu < 0.0) {
      ERROR("f_CSu: xu and xd must not be negative!");
      return std::numeric_limits<double>::quiet_NaN();
   }

   const double s = 1 + 0.25*(qu + qd);
   const double c = sqr(xu - xd) - (qu + 2)*xu + (qd + 2)*xd;
   const double cbar = (xu - qu - 2)*xu - (xd + qd + 2)*xd;
   const double lxu = std::log(xu);
   const double lxd = std::log(xd);
   const double phiy = phi_over_y(xu, xd);
   const double fCSd = -(xu - xd) + (cbar - c*(xu - xd)) * phiy
      + c*(dilog(1.0 - xd/xu) - 0.5*lxu*(lxd - lxu))
      + (s + xd)*lxd + (s - xu)*lxu;

   return xu*(fCSd - 4.0/3*(xu - xd - 1)*phiy
              - 1.0/3*(lxd + lxu)*(lxd - lxu));
}

/**
 * \f$\mathcal{F}_1(\omega)\f$, Eq (25) arxiv:1502.04199
 */
double F1(double w) noexcept {
   if (w < 0.0) {
      ERROR("F1: w must not be negative!");
      return std::numeric_limits<double>::quiet_NaN();
   } else if (w == 0.0) {
      return 0.0;
   } else if (w == 0.25) {
      return -0.5;
   }

   return (w - 0.5)*f_PS(w) - w*(2 + std::log(w));
}

/**
 * \f$\tilde{\mathcal{F}}_1(\omega)\f$, Eq (26) arxiv:1502.04199
 */
double F1t(double w) noexcept {
   return 0.5*f_PS(w);
}

/**
 * \f$\mathcal{F}_2(\omega)\f$, Eq (27) arxiv:1502.04199
 */
double F2(double w) noexcept {
   if (w < 0.0) {
      ERROR("F2: w must not be negative!");
      return std::numeric_limits<double>::quiet_NaN();
   } else if (w == 0.25) {
      return -0.38629436111989062; // 1 - Log[4]
   }

   return 1 + 0.5*(std::log(w) - f_PS(w));
}

/**
 * \f$\mathcal{F}_3(\omega)\f$, Eq (28) arxiv:1502.04199
 * @author Alexander Voigt
 */
double F3(double w) noexcept {
   if (w < 0.0) {
      ERROR("F3: w must not be negative!");
      return std::numeric_limits<double>::quiet_NaN();
   } else if (w == 0.25) {
      return 19.0/4.0;
   } if (w >= 1e2) {
      const double lw = std::log(w);
      const double iw = 1/w;
      return 89./12 + 42./12*lw + iw*(284./360 + 165./360*lw
         + iw*(6199./44100 + 3885./44100*lw
         + iw*(30017./1.0584e6 + 19530./1.0584e6*lw
         + iw*(83351./1.37214e7 + 55440./1.37214e7*lw
         + iw*(34978051./2.597186592e10 + 23603580./2.597186592e10*lw)))));
   }

   return (0.5 + 7.5*w)*(2 + std::log(w)) + (4.25 - 7.5*w)*f_PS(w);
}

/**
 * Barr-Zee 2-loop function with fermion loop and pseudoscalar and Z
 * boson mediators.
 *
 * @param x squared mass ratio (mf/ms)^2.
 * @param y squared mass ratio (mf/mz)^2.
 */
double FPZ(double x, double y) noexcept
{
   if (x < 0 || y < 0) {
      ERROR("FPZ: arguments must not be negative.");
      return std::numeric_limits<double>::quiet_NaN();
   }

   sort(x, y);

   constexpr double eps = 1e-8;

   if (x == 0 || y == 0) {
      return 0;
   } else if (std::abs(1 - x/y) < eps) {
      if (std::abs(x - 0.25) < eps) {
         // -(1 + 2*Log[2])/3 + O(x - 1/4)
         return -0.79543145370663021 - 1.7453806518612167*(x - 0.25);
      }
      return 2*x*(f_PS(x) + std::log(x))/(1 - 4*x);
   }

   return (y*f_PS(x) - x*f_PS(y))/(x - y);
}

/**
 * Barr-Zee 2-loop function with fermion loop and scalar and Z boson
 * mediators.
 *
 * @param x squared mass ratio (mf/ms)^2.
 * @param y squared mass ratio (mf/mz)^2.
 */
double FSZ(double x, double y) noexcept
{
   if (x < 0 || y < 0) {
      ERROR("FSZ: arguments must not be negative.");
      return std::numeric_limits<double>::quiet_NaN();
   }

   sort(x, y);

   constexpr double eps = 1e-8;

   if (x == 0 || y == 0) {
      return 0;
   } else if (std::abs(1 - x/y) < eps) {
      if (std::abs(x - 0.25) < eps) {
         // (-1 + 4*Log[2])/3 + O(x - 1/4)
         return 0.59086290741326041 + 1.2361419555836500*(x - 0.25);
      } else if (x >= 1e3) {
         const double ix = 1/x;
         const double lx = std::log(x);
         return 7./9 + 2./3*lx
            + ix*(37./150 + 1./5*lx
            + ix*(533./7350 + 2./35*lx
            + ix*(1627./79380 + 1./63*lx
            + ix*(18107./3201660 + 1./231*lx))));
      }
      return 2*x*(1 - 4*x + 2*x*f_PS(x) + std::log(x)*(1 - 2*x))/(4*x - 1);
   }

   return (y*f_S(x) - x*f_S(y))/(x - y);
}

/**
 * Barr-Zee 2-loop function with lepton loop and charge scalar and W
 * boson mediators.
 *
 * @param x squared mass ratio (mf/ms)^2.
 * @param y squared mass ratio (mf/mw)^2.
 */
double FCWl(double x, double y) noexcept
{
   if (x < 0 || y < 0) {
      ERROR("FCWl: arguments must not be negative.");
      return std::numeric_limits<double>::quiet_NaN();
   }

   sort(x, y);

   constexpr double eps = 1e-8;

   if (x == 0 || y == 0) {
      return 0;
   } else if (std::abs(1 - x/y) < eps) {
      if (x > f_CSl_large_z) {
         return f_CSl_deg(x);
      }
      const double pi26 = 1.6449340668482264;
      return -f_CSl(x) + x*(-0.5 + x*(3 + (3*x - 2)*(dilog(1 - 1/x) - pi26))
         + (3*x - 0.5)*std::log(x));
   }

   if (x > f_CSl_large_z) {
      // avoid cancellation of the leading terms 3/4*x*y
      return x*y*(f_CSl_tail(x) - f_CSl_tail(y))/(x - y);
   }

   return (y*f_CSl(x) - x*f_CSl(y))/(x - y);
}

namespace {

/**
 * Evaluates the symmetric function F(xu, xd, yu, yd) = F(yu, yd, xu, xd)
 * for (xu, xd) ~ (yu, yd), where xd/xu = yd/yu.  The function f
 * implements the difference quotient representation of F, which is
 * numerically unstable for xu ~ yu.
 *
 * Along xu = mu*(1 + r), yu = mu*(1 - r), xd = md*(1 + r),
 * yd = md*(1 - r) the function F is even in r, F = F0 + c*r^2 + O(r^4).
 * F0 and c are determined from two evaluations at r = r1 and r = r2,
 * where the difference quotient is numerically stable.
 */
template <class Fn>
double symmetric_limit(Fn f, double xu, double xd, double yu, double yd) noexcept
{
   const double mu = 0.5*(xu + yu);
   const double md = 0.5*(xd + yd);
   const double r0 = 0.5*(xu - yu)/mu;
   const double r1 = 2e-3, r2 = 1e-3;

   const auto H = [&] (double r) {
      return f(mu*(1 + r), md*(1 + r), mu*(1 - r), md*(1 - r));
   };

   const double h1 = H(r1), h2 = H(r2);
   const double c = (h1 - h2)/(r1*r1 - r2*r2);

   return h2 + c*(r0*r0 - r2*r2);
}

/// relative difference below which symmetric_limit() is used
constexpr double FCW_eps = 1e-4;

} // anonymous namespace

/**
 * Barr-Zee 2-loop function with up-type quark loop and charge scalar
 * and W boson mediators.
 *
 * @param xu squared mass ratio (mu/ms)^2.
 * @param xd squared mass ratio (md/ms)^2.
 * @param yu squared mass ratio (mu/mw)^2.
 * @param yd squared mass ratio (md/mw)^2.
 * @param qu electric charge count of up-type quark
 * @param qd electric charge count of down-type quark
 */
double FCWu(double xu, double xd, double yu, double yd, double qu, double qd) noexcept
{
   if (xu < 0 || xd < 0 || yu < 0 || yd < 0) {
      ERROR("FCWu: arguments must not be negative.");
      return std::numeric_limits<double>::quiet_NaN();
   }

   const auto F = [qu, qd] (double xu, double xd, double yu, double yd) {
      return (yu*f_CSu(xu, xd, qu, qd) - xu*f_CSu(yu, yd, qu, qd))/(xu - yu);
   };

   // Note: xd/xu == yd/yu, per definition
   if (std::abs(1 - xu/yu) < FCW_eps) {
      return symmetric_limit(F, xu, xd, yu, yd);
   }

   return F(xu, xd, yu, yd);
}

/**
 * Barr-Zee 2-loop function with down-type quark loop and charge
 * scalar and W boson mediators.
 *
 * @param xu squared mass ratio (mu/ms)^2.
 * @param xd squared mass ratio (md/ms)^2.
 * @param yu squared mass ratio (mu/mw)^2.
 * @param yd squared mass ratio (md/mw)^2.
 * @param qu electric charge count of up-type quark
 * @param qd electric charge count of down-type quark
 */
double FCWd(double xu, double xd, double yu, double yd, double qu, double qd) noexcept
{
   if (xu < 0 || xd < 0 || yu < 0 || yd < 0) {
      ERROR("FCWd: arguments must not be negative.");
      return std::numeric_limits<double>::quiet_NaN();
   }

   const auto F = [qu, qd] (double xu, double xd, double yu, double yd) {
      return (yd*f_CSd(xu, xd, qu, qd) - xd*f_CSd(yu, yd, qu, qd))/(xd - yd);
   };

   // Note: xd/xu == yd/yu, per definition
   if (std::abs(1 - xu/yu) < FCW_eps) {
      return symmetric_limit(F, xu, xd, yu, yd);
   }

   return F(xu, xd, yu, yd);
}

/**
 * Källén lambda function \f$\lambda^2(x,y,z) = x^2 + y^2 + z^2 - 2xy - 2yz - 2xz\f$.
 * The arguments u and v are interpreted as squared masses.
 *
 * @param x squared mass
 * @param y squared mass
 * @param z squared mass
 *
 * @return \f$\lambda^2(x,y,z)\f$
 */
double lambda_2(double x, double y, double z) noexcept
{
   return z*z*lambda_2(x/z, y/z);
}

/**
 * \f$\Phi(x,y,z)\f$ function from arxiv:1607.06292 Eq.(68).

 * @note The arguments x, y and z are interpreted as squared masses.
 *
 * @note Proportional to Phi from Davydychev and Tausk, Nucl. Phys. B397 (1993) 23
 *
 * @param x squared mass
 * @param y squared mass
 * @param z squared mass
 *
 * @return \f$\Phi(x,y,z)\f$
 */
double Phi(double x, double y, double z) noexcept
{
   sort(x, y, z);
   const auto u = x/z, v = y/z;
   return phi_uv(u,v)*z*lambda_2(u, v)/2;
}

} // namespace gm2calc
