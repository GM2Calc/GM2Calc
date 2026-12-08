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

/**
 * @file gm2_ffunctions.cpp
 * @brief Implementation of the loop functions.
 */

#include "gm2_ffunctions.hpp"
#include "gm2_dilog.hpp"
#include "gm2_log.hpp"
#include "gm2_numerics.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <tuple>

namespace gm2calc {

namespace {
   /// tolerance for the comparison of the arguments of the loop functions
   constexpr double eps = 10.0*std::numeric_limits<double>::epsilon();

   /// sorts x and y in ascending order
   void sort(double& x, double& y) noexcept
   {
      if (x > y) { std::swap(x, y); }
   }

   /// sorts x, y and z in ascending order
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

   /// 0 <= u <= v <= 1, lambda^2(u,v) > 0; note: phi_pos(u,v) = phi_pos(v,u)
   double phi_pos(double u, double v) noexcept
   {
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

   /// 0 <= u <= v <= 1, lambda^2(u,v) < 0; note: phi_neg(u,v) = phi_neg(v,u)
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

      if (is_equal_rel(v, 1.0, eps)) {
         return phi_neg_1v(u)/lambda;
      }

      const auto sqrtu = std::sqrt(u);
      const auto sqrtv = std::sqrt(v);

      return 2*(+ cl2acos(0.5*(1 + u - v)/sqrtu)
                + cl2acos(0.5*(1 - u + v)/sqrtv)
                + cl2acos(0.5*(-1 + u + v)/(sqrtu*sqrtv)))/lambda;
   }

   /// Phi(u,v) with u = x/z, v = y/z and 0 <= u <= v <= 1
   double phi_uv(double u, double v) noexcept
   {
      const auto lambda = lambda_2(u,v);

      if (is_zero(lambda, eps)) {
         // phi_uv is always multiplied by lambda.  So, in order to
         // avoid nans if lambda == 0, we simply return 0
         return 0.0;
      }

      if (lambda > 0.) {
         return phi_pos(u,v);
      }

      return phi_neg(u,v);
   }

} // anonymous namespace

namespace {

/// the Pade approximants of F1C, ..., F4N are used for |x - 1| < F_PADE_WINDOW
constexpr double F_PADE_WINDOW = 0.4;

/// the Pade approximants of G3 and G4 are used for |x - 1| < G_PADE_WINDOW
constexpr double G_PADE_WINDOW = 0.5;

/// the Pade approximant of f_PS(z) is used for |4z - 1| < FPS_PADE_WINDOW
constexpr double FPS_PADE_WINDOW = 0.2;

// Pade approximants P(t)/Q(t) of the loop functions around x = 1 in
// the variable t = (x - 1)/(x + 1), which maps the branch cut x <= 0
// to |t| >= 1.  Generated with math/pade_approximants.py .

/// [10/10] Pade approximant of G3(x) in t = (x - 1)/(x + 1), |x - 1| < 0.5
const double G3_PADE_P[11] = {
   +3.3333333333333331e-01, -6.5217391304347824e-02, -7.6719367588932808e-01, +1.2550348202522116e-01,
   +6.0892151326933941e-01, -7.9711135546375822e-02, -1.9372211820724405e-01, +1.8499598716124686e-02,
   +2.1080119170613951e-02, -1.1367281813217626e-03, -3.5595420040023760e-04
};
/// denominator coefficients of the Pade approximant of G3, see G3_PADE_P
const double G3_PADE_Q[11] = {
   +1.0000000000000000e+00, +1.3043478260869565e+00, -1.2450592885375493e+00, -1.9649915302089216e+00,
   +3.5573122529644269e-01, +9.3613480341169131e-01, +3.1204493447056378e-02, -1.5418690879721975e-01,
   -1.3766688285466048e-02, +6.2408986894112754e-03, +3.3040051885118517e-04
};

/// [10/10] Pade approximant of G4(x) in t = (x - 1)/(x + 1), |x - 1| < 0.5
const double G4_PADE_P[11] = {
   +1.6666666666666666e-01, -9.4202898550724640e-02, -3.6521739130434783e-01, +1.8302277432712216e-01,
   +2.7619047619047621e-01, -1.1644328211833933e-01, -8.3760124950056303e-02, +2.6815913245542305e-02,
   +8.6900997136945060e-03, -1.6166094757714472e-03, -1.3988622338140634e-04
};
/// denominator coefficients of the Pade approximant of G4, see G4_PADE_P
const double G4_PADE_Q[11] = {
   +1.0000000000000000e+00, +4.3478260869565216e-01, -1.9565217391304348e+00, -7.4534161490683226e-01,
   +1.3043478260869565e+00, +4.1189931350114417e-01, -3.4324942791762014e-01, -8.0764571274734145e-02,
   +3.0286714228025306e-02, +4.0382285637367071e-03, -4.0382285637367073e-04
};

/// [9/9] Pade approximant of F1C(x) in t = (x - 1)/(x + 1), |x - 1| < 0.4
const double F1C_PADE_P[10] = {
   +1.0000000000000000e+00, -3.8181818181818183e-01, -1.9844155844155844e+00, +6.3376623376623376e-01,
   +1.2885850991114149e+00, -3.2151808091657713e-01, -3.0264354545646011e-01, +5.0661412890515060e-02,
   +1.8592386933024622e-02, -1.1953441329019311e-03
};
/// denominator coefficients of the Pade approximant of F1C, see F1C_PADE_P
const double F1C_PADE_Q[10] = {
   +1.0000000000000000e+00, +8.1818181818181823e-01, -1.4025974025974026e+00, -1.0909090909090908e+00,
   +6.0287081339712922e-01, +4.3062200956937802e-01, -8.4435688150858432e-02, -5.0661412890515060e-02,
   +2.5330706445257528e-03, +8.4435688150858433e-04
};

/// [9/9] Pade approximant of F2C(x) in t = (x - 1)/(x + 1), |x - 1| < 0.4
const double F2C_PADE_P[10] = {
   +1.0000000000000000e+00, -2.1428571428571427e-01, -2.0571428571428569e+00, +3.5789473684210527e-01,
   +1.3840601503759398e+00, -1.8420420799898907e-01, -3.3677470988395358e-01, +2.9746635496303783e-02,
   +2.1442069650826838e-02, -7.2818527484604437e-04
};
/// denominator coefficients of the Pade approximant of F2C, see F2C_PADE_P
const double F2C_PADE_Q[10] = {
   +1.0000000000000000e+00, +1.2857142857142858e+00, -1.0285714285714285e+00, -1.6421052631578947e+00,
   +1.8947368421052632e-01, +6.1300309597523217e-01, +3.7151702786377708e-02, -6.6873065015479877e-02,
   -5.5727554179566567e-03, +1.0002381519409382e-03
};

/// [9/9] Pade approximant of F3C(x) in t = (x - 1)/(x + 1), |x - 1| < 0.4
const double F3C_PADE_P[10] = {
   +1.0000000000000000e+00, +2.3571218079664567e+00, -4.1191757273376686e+00, -4.4762182711855196e+00,
   +5.1389010466053602e+00, +2.5680685862306176e+00, -2.4218791926432690e+00, -3.8357874609375936e-01,
   +3.6223050054513806e-01, -2.3563502650904653e-02
};
/// denominator coefficients of the Pade approximant of F3C, see F3C_PADE_P
const double F3C_PADE_Q[10] = {
   +1.0000000000000000e+00, +5.5456861647709510e-01, -2.0271839511945373e+00, -9.4562128288263259e-01,
   +1.4136267822379645e+00, +4.9041702922545111e-01, -3.9661830775783097e-01, -7.3867667065639117e-02,
   +3.7558845743476607e-02, -5.0093572067618224e-04
};

/// [9/9] Pade approximant of F4C(x) in t = (x - 1)/(x + 1), |x - 1| < 0.4
const double F4C_PADE_P[10] = {
   +1.0000000000000000e+00, -3.5091272114598199e-01, -2.3436233742553112e+00, +8.5384593329514924e-01,
   +1.7352858611443098e+00, -6.1390284322467981e-01, -4.2212596086177168e-01, +1.2047243299727632e-01,
   +2.4619112878847854e-02, -3.2098598621174571e-03
};
/// denominator coefficients of the Pade approximant of F4C, see F4C_PADE_P
const double F4C_PADE_Q[10] = {
   +1.0000000000000000e+00, +3.8679219688680494e-01, -1.9376291306502913e+00, -5.7937571113396913e-01,
   +1.2184425386008910e+00, +2.5061807322643570e-01, -2.6797129074534598e-01, -3.3023873601680763e-02,
   +1.4762827998709541e-02, +6.4680951626012268e-04
};

/// [9/9] Pade approximant of F1N(x) in t = (x - 1)/(x + 1), |x - 1| < 0.4
const double F1N_PADE_P[10] = {
   +1.0000000000000000e+00, -8.0000000000000004e-01, -1.7142857142857142e+00, +1.2571428571428571e+00,
   +9.4736842105263153e-01, -6.0007160759040457e-01, -1.8575851393188855e-01, +8.8326239586743793e-02,
   +9.2879256965944269e-03, -1.9304298826634076e-03
};
/// denominator coefficients of the Pade approximant of F1N, see F1N_PADE_P
const double F1N_PADE_Q[10] = {
   +1.0000000000000000e+00, +8.2017495133473949e-72, -1.7142857142857142e+00, -1.2161891051579180e-71,
   +9.4736842105263153e-01, +5.4081992341942388e-72, -1.8575851393188855e-01, -7.2870255265865092e-73,
   +9.2879256965944269e-03, +1.4219884274098167e-74
};

/// [9/9] Pade approximant of F2N(x) in t = (x - 1)/(x + 1), |x - 1| < 0.4
const double F2N_PADE_P[10] = {
   +1.0000000000000000e+00, -5.7142857142857140e-01, -1.9428571428571428e+00, +9.6842105263157896e-01,
   +1.2360902255639097e+00, -5.0116888860807485e-01, -2.8466123291421830e-01, +8.0453233925149012e-02,
   +1.7160931358189208e-02, -1.9304298826634076e-03
};
/// denominator coefficients of the Pade approximant of F2N, see F2N_PADE_P
const double F2N_PADE_Q[10] = {
   +1.0000000000000000e+00, +4.2857142857142855e-01, -1.7142857142857142e+00, -6.3157894736842102e-01,
   +9.4736842105263153e-01, +2.7863777089783281e-01, -1.8575851393188855e-01, -3.7151702786377708e-02,
   +9.2879256965944269e-03, +7.1445582281495594e-04
};

/// [9/9] Pade approximant of F3N(x) in t = (x - 1)/(x + 1), |x - 1| < 0.4
const double F3N_PADE_P[10] = {
   +1.0000000000000000e+00, +1.2747056024828937e-01, -2.4913064915843481e+00, -3.4363160516291269e-01,
   +2.1556079621843129e+00, +3.1653937113863911e-01, -7.4459481959801199e-01, -1.1448505114445540e-01,
   +8.2110692063029594e-02, +1.2959086594184221e-02
};
/// denominator coefficients of the Pade approximant of F3N, see F3N_PADE_P
const double F3N_PADE_Q[10] = {
   +1.0000000000000000e+00, -4.6243725465996352e-02, -2.0002256767986362e+00, +2.8269871002183065e-02,
   +1.3608955345774785e+00, +2.8112784101786706e-02, -3.6108495238969562e-01, -2.1040381013496621e-02,
   +2.9859798768120845e-02, +2.9359274654917650e-03
};

/// [9/9] Pade approximant of F4N(x) in t = (x - 1)/(x + 1), |x - 1| < 0.4
const double F4N_PADE_P[10] = {
   +1.0000000000000000e+00, -4.6181453066587891e-01, -2.6969253144793073e+00, +1.2141490367738070e+00,
   +2.4881085906757971e+00, -1.0517418111906813e+00, -9.0161897094629795e-01, +3.3826591042220727e-01,
   +1.0201404077587670e-01, -3.0509844406026894e-02
};
/// denominator coefficients of the Pade approximant of F4N, see F4N_PADE_P
const double F4N_PADE_Q[10] = {
   +1.0000000000000000e+00, -4.6181453066587891e-01, -2.1419253144793071e+00, +8.8784197225424422e-01,
   +1.5627895072659850e+00, -5.6354555191869926e-01, -4.4361910585578179e-01, +1.3236834898705130e-01,
   +3.8722803895805298e-02, -8.7344508770465061e-03
};

/// [6/6] Pade approximant of f_PS(x/4) in t = (x - 1)/(x + 1), |x - 1| < 0.2
const double FPS_PADE_P[7] = {
   +1.3862943611198906e+00, +6.9712058042596625e-01, -1.7922242736310798e+00, -7.1981387070439073e-01,
   +5.5925161547205382e-01, +1.4010716551609140e-01, -2.4440087208351828e-02
};
/// denominator coefficients of the Pade approximant of FPS, see FPS_PADE_P
const double FPS_PADE_Q[7] = {
   +1.0000000000000000e+00, -3.4956878422925691e-01, -1.2177538576886415e+00, +3.2635552668036993e-01,
   +3.5542863636231192e-01, -5.6218059725888704e-02, -1.4398741742006383e-02
};

/// returns the polynomial sum_n c[n] t^n
template <int N>
double horner(double t, const double (&c)[N]) noexcept
{
   double res = c[N - 1];
   for (int i = N - 2; i >= 0; --i) {
      res = res*t + c[i];
   }
   return res;
}

/// returns the Pade approximant P(t)/Q(t) for t = (x - 1)/(x + 1)
template <int N>
double pade_at_1(double x, const double (&p)[N], const double (&q)[N]) noexcept
{
   const double t = (x - 1)/(x + 1);
   return horner(t, p)/horner(t, q);
}

/**
 * Returns the divided difference (R(1 + a) - R(1 + b))/(a - b) of the
 * Pade approximant R(x) = P(t)/Q(t) with t = (x - 1)/(x + 1).  It is
 * calculated without cancellations from
 *
 *    (R(1 + a) - R(1 + b))/(a - b)
 *       = (DP Q(tb) - P(tb) DQ)/(Q(ta) Q(tb)) * (ta - tb)/(a - b)
 *
 * where DP = (P(ta) - P(tb))/(ta - tb) = sum_n p[n] S(n) with
 * S(n) = (ta^n - tb^n)/(ta - tb) (same for DQ) and
 * (ta - tb)/(a - b) = 2/((a + 2)(b + 2)).  S(n) is calculated by the
 * recursion S(n) = tb*S(n-1) + ta^(n-1).
 */
template <int N>
double pade_divided_difference(double a, double b, const double (&p)[N], const double (&q)[N]) noexcept
{
   const double ta = a/(a + 2);
   const double tb = b/(b + 2);
   double S = 1, tan = 1, dp = p[1], dq = q[1];

   for (int n = 2; n < N; ++n) {
      tan *= ta;          // ta^(n-1)
      S = tb*S + tan;     // S(n)
      dp += p[n]*S;
      dq += q[n]*S;
   }

   const double qb = horner(tb, q);

   return (dp*qb - horner(tb, p)*dq)/(horner(ta, q)*qb)*2/((a + 2)*(b + 2));
}

} // anonymous namespace

double F1C(double x) noexcept {
   if (is_zero(x, eps)) {
      return 4.0;
   }

   const double d = x - 1.0;

   if (std::abs(d) < F_PADE_WINDOW) {
      return pade_at_1(x, F1C_PADE_P, F1C_PADE_Q);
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

   if (std::abs(x - 1) < F_PADE_WINDOW) {
      return pade_at_1(x, F2C_PADE_P, F2C_PADE_Q);
   }

   return 3.0/(2.0*pow3(1.0 - x))*(-3.0 - 2.0*std::log(x) + x*(4.0 - x));
}

double F3C(double x) noexcept {
   // F3C(x) diverges logarithmically for x -> 0
   if (is_zero(x, eps)) {
      return -std::numeric_limits<double>::infinity();
   }

   const double d = x - 1.0;

   if (std::abs(d) < F_PADE_WINDOW) {
      return pade_at_1(x, F3C_PADE_P, F3C_PADE_Q);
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

   if (std::abs(x - 1) < F_PADE_WINDOW) {
      return pade_at_1(x, F4C_PADE_P, F4C_PADE_Q);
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

   if (std::abs(d) < F_PADE_WINDOW) {
      return pade_at_1(x, F1N_PADE_P, F1N_PADE_Q);
   }

   return 2.0/pow4(d)*(1.0 + x*(-6.0 + x*(+3.0 - 6.0 * std::log(x) + 2.0 * x)));
}

double F2N(double x) noexcept {
   if (is_zero(x, eps)) {
      return 3.0;
   }

   if (std::abs(x - 1) < F_PADE_WINDOW) {
      return pade_at_1(x, F2N_PADE_P, F2N_PADE_Q);
   }

   return 3.0/pow3(1.0 - x) * (1.0 + x*(2.0 * std::log(x) - x));
}

double F3N(double x) noexcept {
   if (is_zero(x, eps)) {
      return 8.0/105.0;
   }

   const double d = x - 1.0;

   if (std::abs(d) < F_PADE_WINDOW) {
      return pade_at_1(x, F3N_PADE_P, F3N_PADE_Q);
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

   if (std::abs(x - 1) < F_PADE_WINDOW) {
      return pade_at_1(x, F4N_PADE_P, F4N_PADE_Q);
   }

   return -2.25/pow3(1.0 - x) * (
      + (x + 3.0) * (x * std::log(x) + x - 1.0)
      + (6.0 * x + 2.0) * dilog(1.0 - x)
      );
}

namespace {

/// returns log(y/x)/(y - x) for x > 0 and y > 0, stable for y ~ x
double log_ratio_over_diff(double x, double y) noexcept
{
   const double z = (y - x)/x;
   if (z == 0) {
      return 1/x;
   }
   return std::log1p(z)/(y - x);
}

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
 * the Pade approximant of G4 around 1 is used.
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

   if (std::abs(a) < G_PADE_WINDOW && std::abs(b) < G_PADE_WINDOW) {
      return -pade_divided_difference(a, b, G4_PADE_P, G4_PADE_Q);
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
 * the Pade approximant of G3 around 1 is used.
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

   if (std::abs(a) < G_PADE_WINDOW && std::abs(b) < G_PADE_WINDOW) {
      return -pade_divided_difference(a, b, G3_PADE_P, G3_PADE_Q);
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
   if (std::abs(x - 1) < G_PADE_WINDOW) {
      return pade_at_1(x, G3_PADE_P, G3_PADE_Q);
   }

   return ((x - 1)*(x - 3) + 2*std::log(x))/(2*pow3(x - 1));
}

double G4(double x) noexcept {
   if (x == 0) {
      return 0.5; // avoid 0*log(0)
   }

   if (std::abs(x - 1) < G_PADE_WINDOW) {
      return pade_at_1(x, G4_PADE_P, G4_PADE_Q);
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

/// I(x,y), squared arguments, x == y, x != 0, y != 0, y not close to 1
double Ixx(double x, double y) noexcept {
   const double y2 = sqr(y);
   const double dy = y - 1;
   const double dy2 = sqr(dy);
   const double dxy = (x - y)/dy2;
   const double ly = std::log(y);

   return (dy - ly)/dy2
      + dxy*(0.5 - 0.5*y2 + y*ly)/(dy*y)
      + sqr(dxy)*(1./6 - y + y2*(0.5 + 1./3*y - ly))/y2;
}

/// I(x,y), 0 <= x <= y <= 1, x and y are squared arguments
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

   if (is_equal_rel(y, 1.0, eps_eq)) {
      return I1y(y, x);
   }

   const double lx = std::log(x);
   const double ly = std::log(y);

   return (x*(y - 1)*lx - y*(x - 1)*ly)/((x - 1)*(x - y)*(y - 1));
}

/// Ixyz is evaluated with Ixyz_close for (z - x) < IXYZ_CLOSE_WINDOW*z
constexpr double IXYZ_CLOSE_WINDOW = 0.1;

/**
 * I(x,y,z) for squared arguments 0 < x <= y <= z close to each other.
 *
 * I(x,y,z) is the 2nd divided difference of f(t) = t*log(t).  With
 * f^(n)(t) = (-1)^n (n-2)!/t^(n-1) its Taylor expansion around the mean
 * m = (x + y + z)/3 reads
 *
 *    I(x,y,z) = 1/m sum_{k>=0} (-1)^k h_k(u)/((k + 1)(k + 2)),
 *
 * where u = (x - m, y - m, z - m)/m and h_k are the complete
 * homogeneous symmetric polynomials of degree k in u.  Because of
 * u_1 + u_2 + u_3 = 0 they obey the recursion
 *
 *    h_k = (u_1^2 + u_2^2 + u_3^2)/2 h_{k-2} + u_1 u_2 u_3 h_{k-3}
 *
 * with h_0 = 1, h_1 = 0.  The kth term is bounded by r^k/2 with r =
 * max |u_i|.  For (z - x) < w*z with w = IXYZ_CLOSE_WINDOW one has m >
 * x > (1 - w)*z and r <= 2/3*(z - x)/m < 2/3*w/(1 - w) ~ 0.074, so at
 * most 16 terms are needed for double precision.
 */
double Ixyz_close(double x, double y, double z) noexcept {
   const double m = (x + y + z)/3;
   const double u1 = (x - m)/m, u2 = (y - m)/m, u3 = (z - m)/m;
   const double r = std::max(std::abs(u1), std::abs(u3)); // u1 <= u2 <= u3
   const double c2 = 0.5*(sqr(u1) + sqr(u2) + sqr(u3));
   const double c3 = u1*u2*u3;

   double h3 = 1, h2 = 0, h1 = c2; // h_{k-3}, h_{k-2}, h_{k-1}
   double sum = 0.5 + h1/12;       // terms k = 0, 1, 2
   double rk = sqr(r);             // r^(k-1)

   // k < 30 guarantees termination independent of r
   for (int k = 3; k < 30 && rk > 1e-17; ++k) {
      const double h = c2*h2 + c3*h3;
      sum += ((k % 2) ? -h : h)/((k + 1)*(k + 2));
      h3 = h2; h2 = h1; h1 = h;
      rk *= r;
   }

   return sum/m;
}

/// I(x,y,z), x, y and z are squared arguments
double Ixyz(double x, double y, double z) noexcept {
   sort(x, y, z);

   if (is_zero(z, eps)) {
      return 0;
   }

   if (z - x < IXYZ_CLOSE_WINDOW*z) {
      return Ixyz_close(x, y, z);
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
   } else if (std::abs(4*z - 1) < FPS_PADE_WINDOW) {
      // the formulas below are numerically unstable for z ~ 1/4
      return pade_at_1(4*z, FPS_PADE_P, FPS_PADE_Q);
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

namespace {

/**
 * Evaluates a symmetric function F(x,y) = F(y,x) with x, y > 0.
 *
 * Far from the diagonal, F is calculated from the difference quotient
 * representation f.  Close to the diagonal (x ~ y) the difference
 * quotient becomes numerically unstable.  There, F is expanded in r =
 * (x - y)/(x + y) around the midpoint m = (x + y)/2,
 *
 *    F(m(1 + r), m(1 - r)) = F(m,m) + c r^2 + O(r^4) ,
 *
 * where F(m,m) is given by the function f0 and c is determined from
 * one evaluation of the difference quotient at r = r1, where it is
 * numerically stable.
 *
 * @param f difference quotient representation of F(x,y)
 * @param f0 F(x,x)
 * @param x first argument
 * @param y second argument
 */
template <class F, class F0>
double eval_near_diagonal(F f, F0 f0, double x, double y) noexcept
{
   constexpr double r1 = 1e-3;
   const double m = 0.5*(x + y);
   const double r = 0.5*(x - y)/m;

   if (r == 0) {
      return f0(m);
   } else if (std::abs(r) >= r1) {
      return f(x, y);
   }

   const double fm = f0(m);
   const double c = (f(m*(1 + r1), m*(1 - r1)) - fm)/(r1*r1);

   return fm + c*r*r;
}

/// step size for the interpolation of FPZ(x,x) and FSZ(x,x) around x = 1/4
constexpr double FZ_diag_dx = 1e-4;

/// FPZ(x,x), removable singularity at x = 1/4
double FPZ_diag(double x) noexcept
{
   if (x == 0.25) {
      return -0.79543145370663021; // -(1 + 2*Log[2])/3
   }
   const auto f = [] (double x) {
      return 2*x*(f_PS(x) + std::log(x))/(1 - 4*x);
   };
   return eval_removable(f, x, {{0.25, FZ_diag_dx}});
}

/// FSZ(x,x), removable singularity at x = 1/4
double FSZ_diag(double x) noexcept
{
   if (x == 0.25) {
      return 0.59086290741326041; // (-1 + 4*Log[2])/3
   } else if (x >= 1e3) {
      const double ix = 1/x;
      const double lx = std::log(x);
      return 7./9 + 2./3*lx
         + ix*(37./150 + 1./5*lx
         + ix*(533./7350 + 2./35*lx
         + ix*(1627./79380 + 1./63*lx
         + ix*(18107./3201660 + 1./231*lx))));
   }
   const auto f = [] (double x) {
      return 2*x*(1 - 4*x + 2*x*f_PS(x) + std::log(x)*(1 - 2*x))/(4*x - 1);
   };
   return eval_removable(f, x, {{0.25, FZ_diag_dx}});
}

/// FCWl(x,x)
double FCWl_diag(double x) noexcept
{
   if (x > f_CSl_large_z) {
      return f_CSl_deg(x);
   }
   const double pi26 = 1.6449340668482264;
   return -f_CSl(x) + x*(-0.5 + x*(3 + (3*x - 2)*(dilog(1 - 1/x) - pi26))
      + (3*x - 0.5)*std::log(x));
}

} // anonymous namespace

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
   } else if (x == 0 || y == 0) {
      return 0;
   }

   const auto f = [] (double x, double y) {
      return (y*f_PS(x) - x*f_PS(y))/(x - y);
   };

   return eval_near_diagonal(f, FPZ_diag, x, y);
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
   } else if (x == 0 || y == 0) {
      return 0;
   }

   const auto f = [] (double x, double y) {
      return (y*f_S(x) - x*f_S(y))/(x - y);
   };

   return eval_near_diagonal(f, FSZ_diag, x, y);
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
   } else if (x == 0 || y == 0) {
      return 0;
   }

   const auto f = [] (double x, double y) {
      if (std::min(x, y) > f_CSl_large_z) {
         // avoid cancellation of the leading terms 3/4*x*y
         return x*y*(f_CSl_tail(x) - f_CSl_tail(y))/(x - y);
      }
      return (y*f_CSl(x) - x*f_CSl(y))/(x - y);
   };

   return eval_near_diagonal(f, FCWl_diag, x, y);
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

/**
 * Squared mass ratio of a massless quark relative to its partner in
 * FCWu() and FCWd().  The functions approach their massless limit
 * like delta*log(delta)^2, and for delta < 1e-16 the result is
 * constant up to the numerical noise, which is of the same size as
 * for physical light quarks, e.g. (md/mt)^2 ~ 1e-9.
 */
constexpr double FCW_massless_delta = 1e-20;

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

   // FCWu vanishes faster than mu for mu -> 0
   if (xu == 0 || yu == 0) {
      return 0;
   }

   // massless down-type quark: use the smooth limit md -> 0
   if (xd == 0 || yd == 0) {
      xd = FCW_massless_delta*xu;
      yd = FCW_massless_delta*yu;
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

   // FCWd vanishes faster than md for md -> 0
   if (xd == 0 || yd == 0) {
      return 0;
   }

   // massless up-type quark: use the smooth limit mu -> 0
   if (xu == 0 || yu == 0) {
      xu = FCW_massless_delta*xd;
      yu = FCW_massless_delta*yd;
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
