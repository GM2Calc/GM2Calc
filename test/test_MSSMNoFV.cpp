#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN 1

#include "doctest.h"
#include "check_close.hpp"
#include "gm2calc/MSSMNoFV_onshell.hpp"
#include "gm2calc/gm2_error.hpp"
#include "gm2calc/gm2_uncertainty.hpp"
#include "gm2_linalg.hpp"
#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <sstream>
#include <string>
#include <utility>
#include <Eigen/Core>


namespace {

template <class Derived>
unsigned find_right_like_smuon(const Eigen::MatrixBase<Derived>& ZM)
{
   // Incorrect:
   // return (ZM(0,0) > ZM(0,1)) ? 1 : 0;

   return (std::abs(ZM(0,0)) > std::abs(ZM(0,1))) ? 1 : 0;
}

/// returns model with SLHA-compatible DR-bar input parameters
gm2calc::MSSMNoFV_onshell make_slha_input()
{
   gm2calc::MSSMNoFV_onshell model;
   model.set_verbose_output(true);

   const double Pi = 3.141592653589793;
   const Eigen::Matrix<double,3,3> UnitMatrix
      = Eigen::Matrix<double,3,3>::Identity();

   // fill SM parameters
   model.set_alpha_MZ(0.0077552);               // 1L
   model.set_alpha_thompson(0.00729735);        // 2L
   model.set_g3(std::sqrt(4 * Pi * 0.1184));    // 2L
   model.get_physical().MFt   = 173.34;         // 2L
   model.get_physical().MFb   = 4.18;           // 2L, mb(mb) MS-bar
   model.get_physical().MFm   = 0.1056583715;   // 1L
   model.get_physical().MFtau = 1.777;          // 2L
   model.get_physical().MVWm  = 80.385;         // 1L
   model.get_physical().MVZ   = 91.1876;        // 1L

   // fill pole masses
   model.get_physical().MSvmL   =  5.18860573e+02; // 1L
   model.get_physical().MSm(0)  =  5.05095249e+02; // 1L
   model.get_physical().MSm(1)  =  5.25187016e+02; // 1L
   model.get_physical().MChi(0) =  2.01611468e+02; // 1L
   model.get_physical().MChi(1) =  4.10040273e+02; // 1L
   model.get_physical().MChi(2) =  5.16529941e+02; // 1L
   model.get_physical().MChi(3) =  5.45628749e+02; // 1L
   model.get_physical().MCha(0) =  4.09989890e+02; // 1L
   model.get_physical().MCha(1) =  5.46057190e+02; // 1L
   model.get_physical().MAh(1)  =  1.50000000e+03; // 2L

   // fill DR-bar parameters
   model.set_TB(40);                        // 1L
   model.set_Mu(500);                       // initial guess
   model.set_MassB(200);                    // initial guess
   model.set_MassWB(400);                   // initial guess
   model.set_MassG(2000);                   // 2L
   model.set_mq2(7000 * 7000 * UnitMatrix); // 2L
   model.set_ml2(0, 0, 500 * 500);          // 2L
   model.set_ml2(1, 1, 500 * 500);          // irrelevant
   model.set_ml2(2, 2, 500 * 500);          // 2L
   model.set_md2(7000 * 7000 * UnitMatrix); // 2L
   model.set_mu2(7000 * 7000 * UnitMatrix); // 2L
   model.set_me2(0, 0, 500 * 500);          // 2L
   model.set_me2(1, 1, 500 * 500);          // initial guess
   model.set_me2(2, 2, 500 * 500);          // 2L
   model.set_Au(2, 2, 0);                   // 2L
   model.set_Ad(2, 2, 0);                   // 2L
   model.set_Ae(1, 1, 0);                   // 1L
   model.set_Ae(2, 2, 0);                   // 2L
   model.set_scale(1000);                   // 2L

   return model;
}

gm2calc::MSSMNoFV_onshell setup_slha(double eps)
{
   auto model = make_slha_input();

   // convert DR-bar parameters to on-shell
   model.convert_to_onshell(eps);

   // check for warnings
   if (model.get_problems().have_warning()) {
      std::cout << model.get_problems().get_warnings()  << '\n';
   }

   // check for problems
   if (model.get_problems().have_problem()) {
      std::cout << model.get_problems().get_problems()  << '\n';
   }

   return model;
}

/// sets the GM2Calc input parameters (without calculating the spectrum)
gm2calc::MSSMNoFV_onshell make_gm2calc_input()
{
   gm2calc::MSSMNoFV_onshell model;
   model.set_verbose_output(true);

   const double Pi = 3.141592653589793;
   const Eigen::Matrix<double,3,3> UnitMatrix
      = Eigen::Matrix<double,3,3>::Identity();

   // fill SM parameters
   model.set_alpha_MZ(0.0077552);               // 1L
   model.set_alpha_thompson(0.00729735);        // 2L
   model.set_g3(std::sqrt(4 * Pi * 0.1184));    // 2L
   model.get_physical().MFt   = 173.34;         // 2L
   model.get_physical().MFb   = 4.18;           // 2L, mb(mb) MS-bar
   model.get_physical().MFm   = 0.1056583715;   // 1L
   model.get_physical().MFtau = 1.777;          // 2L
   model.get_physical().MVWm  = 80.385;         // 1L
   model.get_physical().MVZ   = 91.1876;        // 1L

   // fill DR-bar parameters
   model.set_TB(10);                      // 1L
   model.set_Ae(1,1,0);                   // 1L

   // fill on-shell parameters
   model.set_Mu(350);                     // 1L
   model.set_MassB(150);                  // 1L
   model.set_MassWB(300);                 // 1L
   model.set_MassG(1000);                 // 2L
   model.set_mq2(500 * 500 * UnitMatrix); // 2L
   model.set_ml2(500 * 500 * UnitMatrix); // 1L(smuon)/2L
   model.set_md2(500 * 500 * UnitMatrix); // 2L
   model.set_mu2(500 * 500 * UnitMatrix); // 2L
   model.set_me2(500 * 500 * UnitMatrix); // 1L(smuon)/2L
   model.set_Au(2,2,0);                   // 2L
   model.set_Ad(2,2,0);                   // 2L
   model.set_Ae(2,2,0);                   // 2L
   model.set_MA0(1500);                   // 2L
   model.set_scale(454.7);                // 2L

   return model;
}

gm2calc::MSSMNoFV_onshell setup_gm2calc()
{
   auto model = make_gm2calc_input();

   // calculate mass spectrum
   model.calculate_masses();

   return model;
}

} // anonymous namespace


TEST_CASE("right_like_smuon")
{
   Eigen::Matrix<double,2,2> M;
   Eigen::Matrix<double,2,2> Z;
   Eigen::Array<double,2,1> m;

   M(0,0) = 1.0;
   M(0,1) = 0.1;
   M(1,0) = M(0,1);
   M(1,1) = 2.0;

   gm2calc::fs_diagonalize_hermitian<double,double,2>(M, m, Z);

   const auto idx = find_right_like_smuon(Z);
   const auto mR = m(idx); // right-like smuoon

   INFO("Z = " << Z);
   INFO("m = " << m.transpose());
   INFO("Mass of right-like smuon [" << idx << "] = " << mR);

   CHECK(std::abs(mR - M(1,1)) <= std::abs(mR - M(0,0)));
}


TEST_CASE("conversion_to_onshell")
{
   const double eps = 1e-8;

   gm2calc::MSSMNoFV_onshell model(setup_slha(eps));
   model.calculate_DRbar_masses();

   // Note: The parameters me2(1,1), ml2(1,1), Mu, MassB, MassWB are fixed by
   //
   // ml2(1,1) <-> MSvmL
   // me2(1,1) <-> MSm(0) (right-like smuon for this parameter point)
   // MassB    <-> MChi(0) (bino-like neutralino for this parameter point)
   // MassWB   <-> MCha(0) (wino-like chargino)
   // Mu       <-> MCha(1) (higgsino-like chargino)
   //
   // As a result, these masses will agree with the input pole masses
   // to the given precision.
   //
   // The other masses, MChi(1,2,3) and MSm(1), however, will not
   // necessarily agree to that precision, because they are
   // automatically fixed by all other parameters, in particular the
   // on-shell gauge couplings, the resummed Yukawa couplings.  In
   // other words, the other masses are no longer free parameters.
   // They can differ from the given input values because they are
   // calculated with other values for the gauge and Yukawa couplings.

   CHECK_CLOSE(model.get_MSvmL(), model.get_physical().MSvmL  , eps);
   CHECK_CLOSE(model.get_MSm(0) , model.get_physical().MSm(0) , eps);
   CHECK_CLOSE(model.get_MSm(1) , model.get_physical().MSm(1) , 1e-3);
   CHECK_CLOSE(model.get_MChi(0), model.get_physical().MChi(0), eps);
   CHECK_CLOSE(model.get_MChi(1), model.get_physical().MChi(1), 1e-3);
   CHECK_CLOSE(model.get_MChi(2), model.get_physical().MChi(2), 1e-2);
   CHECK_CLOSE(model.get_MChi(3), model.get_physical().MChi(3), 1e-3);
   CHECK_CLOSE(model.get_MCha(0), model.get_physical().MCha(0), eps);
   CHECK_CLOSE(model.get_MCha(1), model.get_physical().MCha(1), eps);
   CHECK_CLOSE(model.get_MA0()  , model.get_physical().MAh(1) , eps);

   CHECK_CLOSE(model.get_MFu()  , model.get_physical().MFu    , eps);
   CHECK_CLOSE(model.get_MFd()  , model.get_physical().MFd    , eps);
   CHECK_CLOSE(model.get_MFc()  , model.get_physical().MFc    , eps);
   CHECK_CLOSE(model.get_MFs()  , model.get_physical().MFs    , eps);
   // model.get_MFb() <-> mb(DR,Q), including higher-order corrections from the  tan(beta) resummation
   // physical.MFb    <-> mb(mb)
   // CHECK_CLOSE(model.get_MFb()  , model.get_physical().MFb    , eps);
   CHECK_CLOSE(model.get_MFt()  , model.get_physical().MFt    , eps);
   CHECK_CLOSE(model.get_MFe()  , model.get_physical().MFe    , eps);
   // model.get_MFm() includes higher-order corrections from the tan(beta) resummation
   CHECK_CLOSE(model.get_MFm()  , model.get_physical().MFm    , 0.1);
   // model.get_MFtau() includes higher-order corrections from the tan(beta) resummation
   CHECK_CLOSE(model.get_MFtau(), model.get_physical().MFtau  , 0.1);
}


namespace {

/// converts model to on-shell scheme and returns the verbose output
std::string convert_to_onshell_with_log(gm2calc::MSSMNoFV_onshell& model, double eps,
                                        unsigned max_iterations = 1000)
{
   std::ostringstream log;
   auto* const cerr_buf = std::cerr.rdbuf(log.rdbuf());
   model.convert_to_onshell(eps, max_iterations);
   std::cerr.rdbuf(cerr_buf);
   return log.str();
}

/// returns the index of the right-like smuon and its pole mass
std::pair<unsigned, double> right_like_smuon_pole(const gm2calc::MSSMNoFV_onshell& model)
{
   Eigen::Array<double,2,1> MSm_pole(model.get_physical().MSm);
   std::sort(MSm_pole.data(), MSm_pole.data() + MSm_pole.size());
   const unsigned right_index = find_right_like_smuon(model.get_ZM());
   return {right_index, MSm_pole(right_index)};
}

} // anonymous namespace

// For this parameter point there are two solutions for me2(1,1): one
// where the right-like smuon has the lighter pole mass MSm(0) = 505
// GeV and one where it has the heavier pole mass MSm(1) = 705 GeV.
// The left-like smuon mass is fixed by the muon sneutrino pole mass and
// is around 525 GeV.  It is closer to 505 GeV (deviation 4%) than to
// 705 GeV, such that the right-like smuon must have the heavier pole
// mass.
TEST_CASE("conversion_to_onshell_me2_two_solutions")
{
   const double eps = 1e-8;

   auto model = make_slha_input();
   model.set_TB(60);
   model.get_physical().MSm(0) = 505;
   model.get_physical().MSm(1) = 705;

   const std::string log = convert_to_onshell_with_log(model, eps);

   INFO(log);

   CHECK(!model.get_problems().have_warning());
   CHECK(!model.get_problems().have_problem());

   model.calculate_DRbar_masses();

   const auto [right_index, MSm_pole] = right_like_smuon_pole(model);

   CHECK(right_index == 1);
   CHECK_CLOSE(model.get_MSm(right_index), MSm_pole, eps);
   CHECK_CLOSE(model.get_MSm(1 - right_index), 525.0, 1e-3);
   CHECK_CLOSE(std::sqrt(model.get_me2(1,1)), 703.64, 1e-4);
}

// For this parameter point there are two solutions for me2(1,1).  The
// left-like smuon mass (around 525 GeV) is 3% above the lighter smuon
// pole mass, such that the right-like smuon must have the heavier pole
// mass 600 GeV.  The result must not depend on the initial guess for
// me2(1,1).
TEST_CASE("conversion_to_onshell_me2_independent_of_initial_guess")
{
   const double eps = 1e-8;

   for (const double me_init: {300.0, 500.0, 600.0, 1000.0}) {
      auto model = make_slha_input();
      model.set_me2(me_init*me_init*Eigen::Matrix<double,3,3>::Identity());
      model.get_physical().MSm(0) = 509.3;
      model.get_physical().MSm(1) = 600;

      const std::string log = convert_to_onshell_with_log(model, eps);

      INFO("initial sqrt(me2(1,1)) = " << me_init << "\n" << log);

      CHECK(!model.get_problems().have_warning());
      CHECK(!model.get_problems().have_problem());

      model.calculate_DRbar_masses();

      const auto [right_index, MSm_pole] = right_like_smuon_pole(model);

      CHECK(right_index == 1);
      CHECK_CLOSE(model.get_MSm(right_index), 600.0, eps);
      CHECK_CLOSE(std::sqrt(model.get_me2(1,1)), 598.40, 1e-4);
   }
}

// For this parameter point there is only one solution for me2(1,1):
// The left-like smuon mass is fixed by the muon sneutrino pole mass and
// is around 525 GeV.  Due to the mixing, the right-like smuon cannot
// have the lighter pole mass MSm(0) = 525 GeV.  The only solution is
// the one where the right-like smuon has the heavier pole mass
// MSm(1) = 705 GeV.
TEST_CASE("conversion_to_onshell_me2_single_solution")
{
   const double eps = 1e-8;

   auto model = make_slha_input();
   model.get_physical().MSm(0) = 525;
   model.get_physical().MSm(1) = 705;

   const std::string log = convert_to_onshell_with_log(model, eps);

   INFO(log);

   CHECK(!model.get_problems().have_warning());
   CHECK(!model.get_problems().have_problem());

   model.calculate_DRbar_masses();

   const auto [right_index, MSm_pole] = right_like_smuon_pole(model);

   CHECK(right_index == 1);
   CHECK_CLOSE(model.get_MSm(right_index), MSm_pole, eps);
   CHECK_CLOSE(model.get_MSvmL(), model.get_physical().MSvmL, eps);
}

// For this parameter point the left-like smuon mass (around 525 GeV)
// deviates by more than 10% from both smuon pole masses 450 GeV and 705
// GeV.  The solution with the smaller deviation (right-like smuon with
// mass 705 GeV) must be chosen and a warning must be flagged.
TEST_CASE("conversion_to_onshell_me2_inconsistent_smuon_pole_masses")
{
   const double eps = 1e-8;

   auto model = make_slha_input();
   model.get_physical().MSm(0) = 450;
   model.get_physical().MSm(1) = 705;

   const std::string log = convert_to_onshell_with_log(model, eps);

   INFO(log);

   CHECK(model.get_problems().inconsistent_smuon_pole_masses());
   CHECK(!model.get_problems().no_me2_convergence());
   CHECK(!model.get_problems().have_problem());
   CHECK(model.get_problems().get_warnings().find("deviates by more than 10% from the smuon pole mass 450 GeV") != std::string::npos);

   model.calculate_DRbar_masses();

   const auto [right_index, MSm_pole] = right_like_smuon_pole(model);

   CHECK(right_index == 1);
   CHECK_CLOSE(model.get_MSm(right_index), 705.0, eps);
}

// For this parameter point the smuon mixing is so large (mu*tan(beta)
// = 80 TeV) that the smuon masses differ by at least around 17 GeV.
// The smuon pole masses 520 GeV and 525 GeV can therefore not be
// reproduced and a warning must be flagged.
TEST_CASE("conversion_to_onshell_me2_no_solution")
{
   const double eps = 1e-8;

   auto model = make_slha_input();
   model.set_Mu(2000);
   model.get_physical().MCha(1) = 2000;
   model.get_physical().MSm(0) = 520;
   model.get_physical().MSm(1) = 525;

   const std::string log = convert_to_onshell_with_log(model, eps);

   INFO(log);

   CHECK(model.get_problems().no_me2_convergence());
   CHECK(!model.get_problems().inconsistent_smuon_pole_masses());
   CHECK(!model.get_problems().no_Mu_MassB_MassWB_convergence());

   const std::string warnings = model.get_problems().get_warnings();
   INFO(warnings);
   CHECK(warnings.find("conversion for me2 failed") != std::string::npos);
   CHECK(warnings.find("left-like smuon") == std::string::npos);
}

// With a single iteration the joint determination of me2(1,1) and the
// muon Yukawa coupling cannot converge for the parameter point of
// conversion_to_onshell_me2_and_muon_yukawa_coupling, because the muon
// Yukawa coupling changes in the first iteration.
TEST_CASE("conversion_to_onshell_me2_and_muon_yukawa_coupling_no_convergence")
{
   const double eps = 1e-8;

   auto model = make_slha_input();
   model.set_Mu(2000);
   model.get_physical().MCha(1) = 2000;
   model.get_physical().MSm(0) = 520;
   model.get_physical().MSm(1) = 600;

   const std::string log = convert_to_onshell_with_log(model, eps, 1);

   INFO(log);

   const auto& problems = model.get_problems();

   CHECK(problems.no_me2_convergence());
   CHECK(problems.get_me2_convergence_problem().iterations == 1);
   CHECK(problems.get_me2_convergence_problem().precision > 0);
   CHECK(log.find("for mse and ym did not converge") != std::string::npos);
   CHECK(problems.get_warnings().find("conversion for me2 failed") != std::string::npos);
}

// Both warnings, the inconsistent smuon pole masses and the missing
// convergence of me2(1,1), are reported together.
TEST_CASE("conversion_to_onshell_me2_inconsistent_and_no_convergence")
{
   const double eps = 1e-8;

   auto model = make_slha_input();
   model.set_Mu(2000);
   model.get_physical().MCha(1) = 2000;
   model.get_physical().MSm(0) = 450;
   model.get_physical().MSm(1) = 705;

   const std::string log = convert_to_onshell_with_log(model, eps, 1);

   INFO(log);

   const auto& problems = model.get_problems();
   const std::string warnings = problems.get_warnings();

   INFO(warnings);

   CHECK(problems.no_me2_convergence());
   CHECK(problems.inconsistent_smuon_pole_masses());
   CHECK(warnings.find("GeV), mass of left-like smuon") != std::string::npos);
}

// For this parameter point the muon Yukawa coupling depends strongly
// on me2(1,1) via Delta_mu, and the smuon masses depend strongly on the
// muon Yukawa coupling via the large smuon mixing (mu*tan(beta) = 80
// TeV).  Both must be determined consistently, such that the
// right-like smuon has its pole mass after the conversion.
TEST_CASE("conversion_to_onshell_me2_and_muon_yukawa_coupling")
{
   const double eps = 1e-8;

   auto model = make_slha_input();
   model.set_Mu(2000);
   model.get_physical().MCha(1) = 2000;
   model.get_physical().MSm(0) = 520;
   model.get_physical().MSm(1) = 600;

   const std::string log = convert_to_onshell_with_log(model, eps);

   INFO(log);

   CHECK(!model.get_problems().have_warning());
   CHECK(!model.get_problems().have_problem());

   model.calculate_DRbar_masses();

   const auto [right_index, MSm_pole] = right_like_smuon_pole(model);

   CHECK(right_index == 1);
   CHECK_CLOSE(model.get_MSm(right_index), MSm_pole, eps);
   CHECK_CLOSE(model.get_MSvmL(), model.get_physical().MSvmL, eps);
}


TEST_CASE("calculate_masses")
{
   const double eps = 1e-15;

   gm2calc::MSSMNoFV_onshell model(setup_gm2calc());
   model.calculate_DRbar_masses();

   CHECK_CLOSE(model.get_MSvmL(), model.get_physical().MSvmL  , eps);
   CHECK_CLOSE(model.get_MSm(0) , model.get_physical().MSm(0) , eps);
   CHECK_CLOSE(model.get_MSm(1) , model.get_physical().MSm(1) , eps);
   CHECK_CLOSE(model.get_MChi(0), model.get_physical().MChi(0), eps);
   CHECK_CLOSE(model.get_MChi(1), model.get_physical().MChi(1), eps);
   CHECK_CLOSE(model.get_MChi(2), model.get_physical().MChi(2), eps);
   CHECK_CLOSE(model.get_MChi(3), model.get_physical().MChi(3), eps);
   CHECK_CLOSE(model.get_MCha(0), model.get_physical().MCha(0), eps);
   CHECK_CLOSE(model.get_MCha(1), model.get_physical().MCha(1), eps);
   CHECK_CLOSE(model.get_MA0()  , model.get_physical().MAh(1) , eps);

   CHECK_CLOSE(model.get_MFu()  , model.get_physical().MFu    , eps);
   CHECK_CLOSE(model.get_MFd()  , model.get_physical().MFd    , eps);
   CHECK_CLOSE(model.get_MFc()  , model.get_physical().MFc    , eps);
   CHECK_CLOSE(model.get_MFs()  , model.get_physical().MFs    , eps);
   // model.get_MFb() <-> mb(DR,Q), including higher-order corrections from the  tan(beta) resummation
   // physical.MFb    <-> mb(mb)
   // CHECK_CLOSE(model.get_MFb()  , model.get_physical().MFb    , eps);
   CHECK_CLOSE(model.get_MFt()  , model.get_physical().MFt    , eps);
   CHECK_CLOSE(model.get_MFe()  , model.get_physical().MFe    , eps);
   // model.get_MFm() includes higher-order corrections from the tan(beta) resummation
   CHECK_CLOSE(model.get_MFm()  , model.get_physical().MFm    , 0.1);
   // model.get_MFtau() includes higher-order corrections from the tan(beta) resummation
   CHECK_CLOSE(model.get_MFtau(), model.get_physical().MFtau  , 0.1);
}


// This test ensures that the Goldstone bosons are always at the first
// position (index 0) in the MAh and MHpm multiplets, even if they are
// heavier than the corresponding Higgs bosons.
TEST_CASE("goldstone_boson_position")
{
   const double eps = 1e-15;
   const double Pi = 3.141592653589793;
   const Eigen::Matrix<double,3,3> UnitMatrix
      = Eigen::Matrix<double,3,3>::Identity();

   gm2calc::MSSMNoFV_onshell model;

   model.set_alpha_MZ(0.0077552);
   model.set_alpha_thompson(0.00729735);
   model.set_g3(std::sqrt(4 * Pi * 0.1184));
   model.get_physical().MFt   = 173.34;
   model.get_physical().MFb   = 4.18;
   model.get_physical().MFm   = 0.1056583715;
   model.get_physical().MFtau = 1.777;
   model.get_physical().MVWm  = 80.385;
   model.get_physical().MVZ   = 91.1876;

   const double cW = model.get_physical().MVWm / model.get_physical().MVZ;
   model.set_g1(std::sqrt(5./3.) * model.get_EL() / cW);
   model.set_g2(model.get_EL()/std::sqrt(1. - cW*cW));
   model.set_TB(2);
   model.set_Mu(500);
   model.set_MassB(200);
   model.set_MassWB(400);
   model.set_MassG(2000);
   model.set_BMu(500); // very small so that MAh < MZ
   model.set_Mu(350);
   model.set_MassB(150);
   model.set_MassWB(300);
   model.set_MassG(1000);
   model.set_mq2(500 * 500 * UnitMatrix);
   model.set_ml2(500 * 500 * UnitMatrix);
   model.set_md2(500 * 500 * UnitMatrix);
   model.set_mu2(500 * 500 * UnitMatrix);
   model.set_me2(500 * 500 * UnitMatrix);
   model.set_Au(2,2,0);
   model.set_Ad(2,2,0);
   model.set_Ae(2,2,0);
   model.set_scale(1000);

   model.calculate_DRbar_masses();

   CHECK(!model.get_problems().have_problem());

   CHECK_CLOSE(model.get_MAh(0), model.get_MVZ(), eps);
   CHECK_CLOSE(model.get_MHpm(0), model.get_MVWm(), eps);
}


TEST_CASE("uncertainty-size")
{
   const auto model = setup_gm2calc();
   const auto damu_0l = gm2calc::calculate_uncertainty_amu_0loop(model);
   const auto damu_1l = gm2calc::calculate_uncertainty_amu_1loop(model);
   const auto damu_2l = gm2calc::calculate_uncertainty_amu_2loop(model);

   CHECK_GT(damu_0l, damu_1l);
   CHECK_GT(damu_1l, damu_2l);
}


TEST_CASE("print")
{
   const auto model = setup_gm2calc();
   std::cout << model;
   std::cout << *static_cast<const gm2calc::MSSMNoFV_onshell_mass_eigenstates*>(&model);
   std::cout << *static_cast<const gm2calc::MSSMNoFV_onshell_soft_parameters*>(&model);
   std::cout << *static_cast<const gm2calc::MSSMNoFV_onshell_susy_parameters*>(&model);
   std::cout << model.get_physical();
}


TEST_CASE("problems")
{
   {
      gm2calc::MSSMNoFV_onshell_problems p;
      CHECK(!p.have_problem());
      CHECK(!p.have_warning());
      CHECK(p.get_problems().empty());
      CHECK(p.get_warnings().empty());
   }

   {
      gm2calc::MSSMNoFV_onshell_problems p;
      p.flag_no_convergence_Mu_MassB_MassWB(1.0, 0);
      CHECK(!p.have_problem());
      CHECK(p.have_warning());
      CHECK(p.no_Mu_MassB_MassWB_convergence());
      p.unflag_no_convergence_Mu_MassB_MassWB();
      CHECK(!p.have_problem());
      CHECK(!p.have_warning());
   }

   {
      gm2calc::MSSMNoFV_onshell_problems p;
      p.flag_no_convergence_me2(1.0, 0);
      CHECK(!p.have_problem());
      CHECK(p.have_warning());
      CHECK(p.no_me2_convergence());
      p.unflag_no_convergence_me2();
      CHECK(!p.have_problem());
      CHECK(!p.have_warning());
   }

   {
      gm2calc::MSSMNoFV_onshell_problems p;
      p.flag_tachyon("h");
      CHECK(p.have_problem());
      CHECK(!p.have_warning());
      CHECK(p.have_tachyon());
   }

   {
      gm2calc::MSSMNoFV_onshell_problems p;
      p.flag_tachyon("h");
      CHECK(p.have_problem());
      CHECK(!p.have_warning());
      p.clear_problems();
      CHECK(!p.have_problem());
      CHECK(!p.have_warning());
   }
}


namespace {

double sqr(double x) noexcept { return x*x; }

} // anonymous namespace

// solve_ewsb() fixes the soft-breaking Higgs mass parameters mHd2 and
// mHu2 by the tree-level EWSB equations.  calculate_DRbar_masses()
// uses these values for the mass calculation, but leaves mHd2 and
// mHu2 unchanged.
TEST_CASE("ewsb")
{
   gm2calc::MSSMNoFV_onshell model(setup_gm2calc());

   // scale of the individual terms in the EWSB equations
   const double scale = std::abs(model.get_vd()*sqr(model.get_Mu()))
      + std::abs(model.get_vu()*model.get_BMu());
   const double eps = 1e-14;

   model.set_mHd2(0);
   model.set_mHu2(0);
   model.calculate_DRbar_masses();
   CHECK(model.get_mHd2() == 0);
   CHECK(model.get_mHu2() == 0);
   CHECK(std::abs(model.get_ewsb_eq_hh_1()) > eps*scale);
   CHECK(std::abs(model.get_ewsb_eq_hh_2()) > eps*scale);

   const auto MAh = model.get_MAh();

   CHECK(model.solve_ewsb() == 0);
   CHECK(std::abs(model.get_ewsb_eq_hh_1()) < eps*scale);
   CHECK(std::abs(model.get_ewsb_eq_hh_2()) < eps*scale);

   // the masses are unchanged, because they are calculated with the
   // EWSB solution in any case
   model.calculate_DRbar_masses();
   CHECK_CLOSE(model.get_MAh(1), MAh(1), 1e-14);

   // no solution for vd = 0: parameters remain unchanged
   model.set_vd(0);
   model.set_mHd2(1);
   model.set_mHu2(2);
   CHECK(model.solve_ewsb_tree_level() != 0);
   CHECK(model.get_mHd2() == 1);
   CHECK(model.get_mHu2() == 2);
}


// tree-level relations between the DR-bar masses and the couplings
TEST_CASE("DR-bar_mass_relations")
{
   const double eps = 1e-14;

   gm2calc::MSSMNoFV_onshell model(setup_gm2calc());
   model.calculate_DRbar_masses();

   const auto& me = static_cast<const gm2calc::MSSMNoFV_onshell_mass_eigenstates&>(model);

   // cos(theta_W) = MW/MZ and v = 2 MW/g2 = sqrt(vd^2 + vu^2)
   CHECK_CLOSE(std::cos(me.ThetaW()), model.get_MVWm()/model.get_MVZ(), eps);
   CHECK_CLOSE(me.v(), std::sqrt(sqr(model.get_vd()) + sqr(model.get_vu())), eps);

   CHECK(model.get_mass_matrix_VG() == 0);

   // Goldstone bosons are at index 0 and have the mass of the gauge
   // bosons (up to rounding errors of order eps*(MA/MZ)^2 from the
   // numerical diagonalization)
   CHECK_CLOSE(model.get_MAh(0), model.get_MVZ(), 1e-10);
   CHECK_CLOSE(model.get_MHpm(0), model.get_MVWm(), 1e-10);
   CHECK(model.get_MPseudoscalarHiggs()(0) == model.get_MAh(1));
   CHECK(model.get_MChargedHiggs()(0) == model.get_MHpm(1));
}


TEST_CASE("copy_DRbar_masses_to_pole_masses")
{
   gm2calc::MSSMNoFV_onshell model(setup_gm2calc());
   model.calculate_DRbar_masses();

   model.set_physical(gm2calc::MSSMNoFV_onshell_physical());
   CHECK(model.get_physical().MSvmL == 0);

   model.copy_DRbar_masses_to_pole_masses();

   const auto& p = model.get_physical();

   CHECK(p.MSvmL == model.get_MSvmL());
   CHECK((p.MSm == model.get_MSm()).all());
   CHECK((p.MChi == model.get_MChi()).all());
   CHECK((p.MCha == model.get_MCha()).all());
   CHECK((p.MAh == model.get_MAh()).all());
   CHECK((p.MHpm == model.get_MHpm()).all());
   CHECK(p.ZN == model.get_ZN());
   CHECK(p.MVWm == model.get_MVWm());
}


// For M1 < 0 the bino-like neutralino has a complex mixing matrix row
// in the Haber-Kane convention and a negative mass in the SLHA
// convention (as one of the Higgsino-like neutralinos).  The
// conversion back to the Haber-Kane convention reproduces the mixing
// matrix up to the (unphysical) signs of its rows.
TEST_CASE("neutralino_conventions")
{
   const double eps = 1e-15;

   gm2calc::MSSMNoFV_onshell model(setup_gm2calc());
   model.set_MassB(-model.get_MassB());
   model.calculate_DRbar_masses();
   model.copy_DRbar_masses_to_pole_masses();

   auto p = model.get_physical();
   const auto MChi_hk = p.MChi;
   const auto ZN_hk = p.ZN;

   REQUIRE((MChi_hk >= 0).all());
   REQUIRE(ZN_hk.imag().cwiseAbs().maxCoeff() > 0.1);

   p.convert_to_slha();

   CHECK(p.ZN.imag().cwiseAbs().maxCoeff() < eps);
   CHECK((p.MChi < 0).count() >= 1);
   CHECK((p.MChi.abs() == MChi_hk).all());

   p.convert_to_hk();

   CHECK((p.MChi == MChi_hk).all());

   for (int i = 0; i < 4; ++i) {
      INFO("row " << i);
      const double d = std::min((p.ZN.row(i) - ZN_hk.row(i)).cwiseAbs().maxCoeff(),
                                (p.ZN.row(i) + ZN_hk.row(i)).cwiseAbs().maxCoeff());
      CHECK(d < eps);
   }
}


// Invalid input parameters must be rejected with an EInvalidInput
// exception.  With force output, only a warning is printed.
TEST_CASE("invalid_input")
{
   using Model = gm2calc::MSSMNoFV_onshell;

   // GM2Calc input: checked in calculate_masses()
   const std::pair<const char*, std::function<void(Model&)>> invalid_gm2calc[] = {
      {"Q = 0"          , [] (Model& m) { m.set_scale(0); }},
      {"alpha(MZ) < 0"  , [] (Model& m) { m.set_alpha_MZ(-1); }},
      {"alpha(0) = 0"   , [] (Model& m) { m.set_alpha_thompson(0); }},
      {"alpha_s < 0"    , [] (Model& m) { m.set_g3(std::sqrt(-1.0)); }},
      {"mb(mb) = 0"     , [] (Model& m) { m.get_physical().MFb = 0; }},
      {"MW < 0"         , [] (Model& m) { m.get_physical().MVWm = -80; }},
      {"MZ < 0"         , [] (Model& m) { m.get_physical().MVZ = -91; }},
      {"m_mu < 0"       , [] (Model& m) { m.get_physical().MFm = -0.1; }},
      {"tan(beta) < 0"  , [] (Model& m) { m.set_TB(-10); }},
      {"tan(beta) = 1"  , [] (Model& m) { m.set_TB(1); }},
      {"MA = 0"         , [] (Model& m) { m.set_MA0(0); }},
      {"mq2(1,1) = 0"   , [] (Model& m) { m.set_mq2(0, 0, 0); }},
      {"mu2(2,2) = 0"   , [] (Model& m) { m.set_mu2(1, 1, 0); }},
      {"md2(3,3) = 0"   , [] (Model& m) { m.set_md2(2, 2, 0); }},
      {"ml2(1,1) = 0"   , [] (Model& m) { m.set_ml2(0, 0, 0); }},
      {"me2(2,2) = 0"   , [] (Model& m) { m.set_me2(1, 1, 0); }},
   };

   REQUIRE_NOTHROW(setup_gm2calc());

   for (const auto& p: invalid_gm2calc) {
      INFO(p.first);

      auto model = make_gm2calc_input();
      p.second(model);
      CHECK_THROWS_AS(model.calculate_masses(), gm2calc::EInvalidInput);

      auto model_force = make_gm2calc_input();
      p.second(model_force);
      model_force.do_force_output(true);
      CHECK_NOTHROW(model_force.calculate_masses());
   }

   // SLHA input: checked in convert_to_onshell()
   const std::pair<const char*, std::function<void(Model&)>> invalid_slha[] = {
      {"MCha(1) = 0"    , [] (Model& m) { m.get_physical().MCha(0) = 0; }},
      {"MCha(2) = 0"    , [] (Model& m) { m.get_physical().MCha(1) = 0; }},
      {"tan(beta) = 1"  , [] (Model& m) { m.set_TB(1); }},
      {"mq2(2,2) = 0"   , [] (Model& m) { m.set_mq2(1, 1, 0); }},
   };

   for (const auto& p: invalid_slha) {
      INFO(p.first);

      auto model = make_slha_input();
      p.second(model);
      CHECK_THROWS_AS(model.convert_to_onshell(1e-8), gm2calc::EInvalidInput);
   }
}
