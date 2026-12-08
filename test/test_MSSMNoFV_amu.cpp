#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN 1

#include "doctest.h"
#include "check_close.hpp"
#include "gm2calc/gm2_1loop.hpp"
#include "gm2calc/gm2_2loop.hpp"
#include "gm2calc/MSSMNoFV_onshell.hpp"
#include "MSSMNoFV/gm2_1loop_helpers.hpp"
#include "gm2_ffunctions.hpp"
#include <cmath>
#include <initializer_list>
#include <string>
#include <utility>
#include <Eigen/Core>


namespace {

double sqr(double x) noexcept { return x*x; }

struct Parameters {
   double M1{150}, M2{300}, mu{350};
   double ML{500}, ME{500}, MSQ{2000};
   double At{0}, MG{2000}, MA{1500};
   double TB{10}, Q{454.7};
};

gm2calc::MSSMNoFV_onshell setup(const Parameters& p)
{
   gm2calc::MSSMNoFV_onshell model;

   const double Pi = 3.141592653589793;
   const Eigen::Matrix<double,3,3> UnitMatrix
      = Eigen::Matrix<double,3,3>::Identity();

   model.set_alpha_MZ(0.0077552);
   model.set_alpha_thompson(0.00729735);
   model.set_g3(std::sqrt(4 * Pi * 0.1184));
   model.get_physical().MFt   = 173.34;
   model.get_physical().MFb   = 4.18;
   model.get_physical().MFm   = 0.1056583715;
   model.get_physical().MFtau = 1.777;
   model.get_physical().MVWm  = 80.385;
   model.get_physical().MVZ   = 91.1876;
   model.set_TB(p.TB);
   model.set_Ae(1,1,0);
   model.set_Mu(p.mu);
   model.set_MassB(p.M1);
   model.set_MassWB(p.M2);
   model.set_MassG(p.MG);
   model.set_mq2(p.MSQ * p.MSQ * UnitMatrix);
   model.set_ml2(p.ML * p.ML * UnitMatrix);
   model.set_md2(p.MSQ * p.MSQ * UnitMatrix);
   model.set_mu2(p.MSQ * p.MSQ * UnitMatrix);
   model.set_me2(p.ME * p.ME * UnitMatrix);
   model.set_Au(2,2,p.At);
   model.set_Ad(2,2,0);
   model.set_Ae(2,2,0);
   model.set_MA0(p.MA);
   model.set_scale(p.Q);
   model.calculate_masses();

   return model;
}

/// returns ratio of full 1-loop result and mass-insertion approximation
double ratio_1L_MIA(const Parameters& p)
{
   const auto model = setup(p);
   return gm2calc::calculate_amu_1loop_non_tan_beta_resummed(model)
      / gm2calc::amu1Lapprox_non_tan_beta_resummed(model);
}

} // anonymous namespace


// For heavy SUSY masses the full 1-loop result must approach the
// mass-insertion approximation, Eq (6.1) arxiv:1311.1775, up to terms
// that are not tan(beta)-enhanced, i.e.
//
//    full/MIA = 1 - c/tan(beta) + O(M_W^2/M_SUSY^2)
//
// The mass-insertion approximation is an independent calculation,
// such that this tests the couplings, signs and normalization of the
// full 1-loop contributions.
TEST_CASE("1-loop_vs_mass_insertion_approximation")
{
   const double s = 30; // scale factor for SUSY masses

   struct Masses { double M1, M2, mu, ML, ME; };

   const Masses masses[] = {
      { 200, 300, 400, 500, 600},
      {-200, 300, 400, 500, 600},
      { 200,-300, 400, 500, 600},
      { 200, 300,-400, 500, 600},
      { 600, 500, 400, 300, 200},
      { 300, 301, 302, 303, 304},
   };

   for (const auto& m: masses) {
      Parameters p;
      p.M1 = s*m.M1; p.M2 = s*m.M2; p.mu = s*m.mu;
      p.ML = s*m.ML; p.ME = s*m.ME;
      p.MSQ = s*2000; p.MG = s*2000; p.MA = s*1500; p.Q = s*500;

      p.TB = 10;
      const double c10 = (1 - ratio_1L_MIA(p))*p.TB;
      p.TB = 40;
      const double c40 = (1 - ratio_1L_MIA(p))*p.TB;

      INFO("M1 = " << p.M1 << ", M2 = " << p.M2 << ", mu = " << p.mu
           << ", ML = " << p.ML << ", ME = " << p.ME
           << ", c(tb=10) = " << c10 << ", c(tb=40) = " << c40);

      // deviation from MIA is a non-tan(beta)-enhanced O(1) effect
      CHECK(std::abs(c10) < 0.5);
      // ... which scales as 1/tan(beta)
      CHECK_CLOSE(c10, c40, 0.02);
   }
}


// The B-muL-muR contribution is proportional to M1 and vanishes for
// M1 = 0.  (M1 = 0 is set after the mass calculation, which rejects
// it.)
TEST_CASE("amu1LBmuLmuR_vanishes_for_zero_M1")
{
   auto model = setup(Parameters());
   CHECK(gm2calc::amu1LBmuLmuR(model) != 0);

   model.set_MassB(0);
   CHECK(gm2calc::amu1LBmuLmuR(model) == 0);
}


// The tan(beta)-enhanced stop-Higgsino contribution to Delta_b,
// Eqs (32), (33) and (103) of arxiv:0901.2065 in the decoupling limit,
// is linear in At:
//
//    Delta_b(At) - Delta_b(0) = tan(beta) yt^2/(16 Pi^2) At mu I(mtL,mtR,mu)
TEST_CASE("Delta_b_stop_higgsino")
{
   const double oneOver16PiSqr = 1/(16*9.869604401089358);

   for (const double tb: {10., 40.}) {
      for (const double At: {-2000., 1000., 3000.}) {
         Parameters p;
         p.TB = tb;
         p.mu = 1000;
         p.MSQ = 1500;
         p.MA = 500;

         p.At = 0;
         const auto model_0 = setup(p);
         p.At = At;
         const auto model_At = setup(p);

         const double yt = model_At.get_Yu(2,2);
         const double I = gm2calc::Iabc(p.MSQ, p.MSQ, std::abs(p.mu));
         const double expected = tb*yt*yt*oneOver16PiSqr*At*p.mu*I;

         INFO("tan(beta) = " << tb << ", At = " << At);

         CHECK(expected != 0);
         CHECK_CLOSE(gm2calc::delta_bottom_correction(model_At)
                     - gm2calc::delta_bottom_correction(model_0),
                     expected, 1e-10);
      }
   }
}


namespace {

using Amu_function = double (*)(const gm2calc::MSSMNoFV_onshell&);

/**
 * Sets the parameters in the list tied equal to the parameter var and
 * checks that f is continuous in var at this degenerate point L, i.e.
 *
 *    |f(L*(1 +- delta)) - f(L)| <= 3*|f'(L)|*L*delta + eps*|f(L)|
 *
 * for delta = 1e-3, ..., 1e-12, where f'(L) is estimated from a
 * finite difference.
 */
void check_continuity(const std::string& name, Parameters p, double Parameters::* var,
                      std::initializer_list<double Parameters::*> tied, Amu_function f,
                      double eps = 1e-10)
{
   for (const auto t: tied) {
      p.*t = p.*var;
   }

   const double L = p.*var;
   const auto f_at = [&] (double x) { Parameters q = p; q.*var = x; return f(setup(q)); };
   const double f0 = f_at(L);
   const double h = 1e-3;
   const double slope = std::abs(f_at(L*(1 + h)) - f_at(L*(1 - h)))/(2*h);

   INFO(name << ": f(" << L << ") = " << f0);

   REQUIRE(std::isfinite(f0));

   for (const double delta: {1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10, 1e-11, 1e-12}) {
      for (const double sign: {-1.0, 1.0}) {
         const double fd = f_at(L*(1 + sign*delta));
         INFO("delta = " << sign*delta << ", f(L*(1 + delta)) = " << fd);
         CHECK(std::abs(fd - f0) <= 3*slope*delta + eps*std::abs(f0));
      }
   }
}

} // anonymous namespace


// Degenerate mass parameters lead to removable singularities in the
// loop functions.  This test checks that the contributions are finite
// and continuous at these points.
TEST_CASE("continuity_at_degenerate_parameters")
{
   using P = Parameters;

   const std::pair<const char*, Amu_function> functions[] = {
      {"amu1L", gm2calc::calculate_amu_1loop},
      {"amu2L", gm2calc::calculate_amu_2loop},
      {"amu1Lapprox", gm2calc::amu1Lapprox},
   };

   P p0;
   p0.ME = 450;

   P p_all; // all SUSY masses equal
   p_all.M1 = p_all.M2 = p_all.mu = p_all.ML = p_all.ME = p_all.MSQ = p_all.MG = p_all.MA = 500;

   P p_heavy; // light electroweakinos, heavy sleptons
   p_heavy.M1 = p_heavy.M2 = p_heavy.mu = 150;
   p_heavy.ML = p_heavy.ME = 20000;

   P p_mu; // stop-Higgsino degeneracy in Delta_b
   p_mu.mu = 2000;
   p_mu.MG = 2500;

   for (const auto& [fname, f]: functions) {
      const std::string fn(fname);
      check_continuity(fn + ": M2 = mu", p0, &P::M2, {&P::mu}, f);
      check_continuity(fn + ": M1 = mu", p0, &P::M1, {&P::mu}, f);
      check_continuity(fn + ": M1 = M2", p0, &P::M1, {&P::M2}, f);
      check_continuity(fn + ": M1 = M2 = mu", p0, &P::M1, {&P::M2, &P::mu}, f);
      check_continuity(fn + ": ML = ME", p0, &P::ML, {&P::ME}, f);
      check_continuity(fn + ": M1 = ML = ME", p0, &P::M1, {&P::ML, &P::ME}, f);
      check_continuity(fn + ": M2 = ML", p0, &P::M2, {&P::ML}, f);
      check_continuity(fn + ": mu = ML", p0, &P::mu, {&P::ML}, f);
      check_continuity(fn + ": all equal", p_all, &P::M1, {&P::M2, &P::mu, &P::ML, &P::ME}, f);
      check_continuity(fn + ": M2 = mu, heavy sleptons", p_heavy, &P::M2, {&P::mu}, f);
      check_continuity(fn + ": MSQ = MG", p0, &P::MSQ, {&P::MG}, f);
      check_continuity(fn + ": MSQ = mu", p_mu, &P::MSQ, {&P::mu}, f);
   }
}


// Only the products M_i*mu*conj(BMu), A_f*conj(M_i) and A_f*mu of the
// complex MSSM parameters are physical.  Therefore, a_mu must be
// invariant under a simultaneous sign change of mu, M1, M2, M3 and all
// trilinear couplings A_f (with BMu, i.e. MA, unchanged).  This tests
// the sign conventions of all contributions, in particular of the
// (complex) neutralino mixing matrix and the tan(beta) resummation.
TEST_CASE("sign_symmetry")
{
   struct Point {
      double M1, M2, mu, MG, ML, ME, MSQ, MA, TB;
      double Amu, Atau, At, Ab;
   };

   const Point points[] = {
      { 150,  300,  350, 2000,  500,  500, 2000, 1500, 10,    0,    0,    0,    0},
      { 150,  300,  350, 2000,  500,  500, 2000, 1500, 10,  800, -500, 1500, -700},
      {-200,  300,  400, 1500,  400,  600, 1800, 1000, 50,  300,  200, -900,  400},
      { 600, -500,  400, 2500,  300,  200, 3000,  800, 40, -100,  700, 2000, 1000},
      { 300,  301, -302, 1000,  303,  304, 1500,  700, 20,  500, -500,  500, -500},
   };

   const auto make_model = [] (const Point& pt, double s) {
      Parameters p;
      p.M1 = s*pt.M1; p.M2 = s*pt.M2; p.mu = s*pt.mu; p.MG = s*pt.MG;
      p.ML = pt.ML; p.ME = pt.ME; p.MSQ = pt.MSQ; p.MA = pt.MA; p.TB = pt.TB;
      p.At = s*pt.At;
      auto model = setup(p);
      model.set_Ae(1, 1, s*pt.Amu);
      model.set_Ae(2, 2, s*pt.Atau);
      model.set_Ad(2, 2, s*pt.Ab);
      model.calculate_masses();
      return model;
   };

   using Fn = double (*)(const gm2calc::MSSMNoFV_onshell&);

   const std::pair<const char*, Fn> functions[] = {
      {"calculate_amu_1loop", gm2calc::calculate_amu_1loop},
      {"calculate_amu_1loop_non_tan_beta_resummed", gm2calc::calculate_amu_1loop_non_tan_beta_resummed},
      {"amu1LChi0", gm2calc::amu1LChi0},
      {"amu1LChipm", gm2calc::amu1LChipm},
      {"amu1Lapprox", gm2calc::amu1Lapprox},
      {"amu1Lapprox_non_tan_beta_resummed", gm2calc::amu1Lapprox_non_tan_beta_resummed},
      {"calculate_amu_2loop", gm2calc::calculate_amu_2loop},
      {"calculate_amu_2loop_non_tan_beta_resummed", gm2calc::calculate_amu_2loop_non_tan_beta_resummed},
      {"amu2LFSfapprox", gm2calc::amu2LFSfapprox},
      {"amu2LFSfapprox_non_tan_beta_resummed", gm2calc::amu2LFSfapprox_non_tan_beta_resummed},
      {"amu2LChipmPhotonic", gm2calc::amu2LChipmPhotonic},
      {"amu2LChi0Photonic", gm2calc::amu2LChi0Photonic},
      {"amu2LaSferm", gm2calc::amu2LaSferm},
      {"amu2LaCha", gm2calc::amu2LaCha},
      {"delta_mu_correction", gm2calc::delta_mu_correction},
      {"delta_tau_correction", gm2calc::delta_tau_correction},
      {"delta_bottom_correction", gm2calc::delta_bottom_correction},
      {"tan_beta_cor", gm2calc::tan_beta_cor},
   };

   const double eps = 1e-12;

   for (const auto& pt: points) {
      const auto model_p = make_model(pt, +1);
      const auto model_m = make_model(pt, -1);

      for (const auto& [name, fn]: functions) {
         const double vp = fn(model_p);
         const double vm = fn(model_m);
         INFO(std::string(name) << ": M1 = " << pt.M1 << ", M2 = " << pt.M2 << ", mu = " << pt.mu
              << ", TB = " << pt.TB << ", At = " << pt.At
              << ": " << vp << " vs. " << vm << " (rel. diff. " << (vp - vm)/vp << ")");
         CHECK(std::isfinite(vp));
         CHECK_CLOSE(vp, vm, eps);
      }
   }

   // cross-check: a sign change of mu alone changes the sign of the
   // dominant (tan(beta)-enhanced) contributions
   {
      auto pt = points[0];
      const double amu = gm2calc::calculate_amu_1loop(make_model(pt, +1));
      pt.mu = -pt.mu;
      const double amu_flipped = gm2calc::calculate_amu_1loop(make_model(pt, +1));
      INFO("amu(mu) = " << amu << ", amu(-mu) = " << amu_flipped);
      CHECK(amu*amu_flipped < 0);
   }
}


// For heavy SUSY masses the photonic 2-loop contributions contain the
// leading QED logarithm, see Degrassi, Giudice, arxiv:hep-ph/9803384,
//
//    amu2L(photonic) = amu1L(chi) * (-4 alpha/Pi log(M_SUSY/m_mu) + c)
//                      + O(M_W^2/M_SUSY^2),
//
// where amu1L(chi) is the 1-loop chargino + neutralino contribution
// and alpha = alpha(0).  When all SUSY masses and the renormalization
// scale are scaled by a factor lambda, c is constant (up to
// O(M_W^2/M_SUSY^2)) and the ratio R = amu2L(photonic)/amu1L(chi)
// changes by -4 alpha/Pi log(lambda).
TEST_CASE("2-loop_photonic_leading_log")
{
   const double pi = 3.141592653589793;

   struct Masses { double M1, M2, mu, ML, ME; };

   const Masses masses[] = {
      { 200, 300, 400, 500, 600},
      {-200, 300, 400, 500, 600},
      { 600, 500,-400, 300, 200},
   };

   for (const auto& m: masses) {
      double alpha = 0;

      const auto ratio = [&] (double s) {
         Parameters p;
         p.M1 = s*m.M1; p.M2 = s*m.M2; p.mu = s*m.mu;
         p.ML = s*m.ML; p.ME = s*m.ME;
         p.MSQ = s*2000; p.MG = s*2000; p.MA = s*1500; p.Q = s*500;
         const auto model = setup(p);
         alpha = sqr(model.get_EL0())/(4*pi);
         return (gm2calc::amu2LChipmPhotonic(model) + gm2calc::amu2LChi0Photonic(model))
              / (gm2calc::amu1LChipm(model) + gm2calc::amu1LChi0(model));
      };

      const double s1 = 30, s2 = 100;
      const double coeff = (ratio(s2) - ratio(s1))/std::log(s2/s1);

      INFO("M1 = " << m.M1 << ", M2 = " << m.M2 << ", mu = " << m.mu
           << ", ML = " << m.ML << ", ME = " << m.ME);

      CHECK_CLOSE(coeff, -4*alpha/pi, 1e-4);
   }
}


// For degenerate SUSY masses M1 = M2 = mu = ML = ME = M_SUSY >> M_W
// the 1-loop contribution becomes, up to terms that are not
// tan(beta)-enhanced (Moroi, arxiv:hep-ph/9512396; Stöckinger,
// arxiv:hep-ph/0609168, Eq. (72))
//
//    amu1L = (5 g2^2 + gY^2)/(192 Pi^2) m_mu^2/M_SUSY^2 tan(beta)
//
// The terms that are not tan(beta)-enhanced are eliminated by
// extrapolation from two values of tan(beta), assuming
// amu1L/amu1L(Moroi) = r - c/tan(beta).
TEST_CASE("1-loop_degenerate_limit")
{
   const double pi = 3.141592653589793;
   const double M = 10000;

   const auto ratio = [&] (double tb) {
      Parameters p;
      p.M1 = M; p.M2 = M; p.mu = M; p.ML = M; p.ME = M;
      p.MSQ = 2*M; p.MG = 2*M; p.MA = M; p.Q = M; p.TB = tb;
      const auto model = setup(p);
      const double g1 = model.get_gY(), g2 = model.get_g2(), mm = model.get_MM();
      const double amu_moroi = (5*sqr(g2) + sqr(g1))/(192*sqr(pi))*sqr(mm/M)*tb;
      return gm2calc::calculate_amu_1loop_non_tan_beta_resummed(model)/amu_moroi;
   };

   const double tb1 = 20, tb2 = 80;
   const double r = (tb2*ratio(tb2) - tb1*ratio(tb1))/(tb2 - tb1);

   CHECK_CLOSE(r, 1.0, 1e-4);
}
