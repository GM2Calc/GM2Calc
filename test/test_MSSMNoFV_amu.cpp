#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN 1

#include "doctest.h"
#include "gm2calc/gm2_1loop.hpp"
#include "gm2calc/MSSMNoFV_onshell.hpp"
#include "MSSMNoFV/gm2_1loop_helpers.hpp"
#include "gm2_ffunctions.hpp"
#include <cmath>
#include <Eigen/Core>


#define CHECK_CLOSE(a,b,eps)                            \
   do {                                                 \
      CHECK((a) == doctest::Approx(b).epsilon(eps));    \
   } while (0)


namespace {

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
