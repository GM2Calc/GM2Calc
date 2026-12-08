#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN 1

#include "doctest.h"
#include "check_close.hpp"
#include "gm2calc/THDM.hpp"
#include "gm2calc/gm2_1loop.hpp"
#include "gm2calc/gm2_2loop.hpp"
#include "gm2calc/gm2_error.hpp"
#include "THDM/gm2_2loop_helpers.hpp"
#include "read_data.hpp"

#include <cmath>
#include <functional>
#include <initializer_list>
#include <limits>
#include <sstream>
#include <utility>


namespace {

double sqr(double x) noexcept { return x*x; }

const double pi = 3.1415926535897932;

} // anonymous namespace


TEST_CASE("int_to_yukawa_type")
{
   CHECK_THROWS(gm2calc::thdm::int_to_cpp_yukawa_type(0));

   CHECK(gm2calc::thdm::int_to_cpp_yukawa_type(1) == gm2calc::thdm::Yukawa_type::type_1);
   CHECK(gm2calc::thdm::int_to_cpp_yukawa_type(2) == gm2calc::thdm::Yukawa_type::type_2);
   CHECK(gm2calc::thdm::int_to_cpp_yukawa_type(3) == gm2calc::thdm::Yukawa_type::type_X);
   CHECK(gm2calc::thdm::int_to_cpp_yukawa_type(4) == gm2calc::thdm::Yukawa_type::type_Y);
   CHECK(gm2calc::thdm::int_to_cpp_yukawa_type(5) == gm2calc::thdm::Yukawa_type::aligned);
   CHECK(gm2calc::thdm::int_to_cpp_yukawa_type(6) == gm2calc::thdm::Yukawa_type::general);

   CHECK_THROWS(gm2calc::thdm::int_to_cpp_yukawa_type(7));
}


void test_tree_level_spectrum(gm2calc::thdm::Yukawa_type yukawa_type)
{
   const double eps = 1e-14;

   // parameter point where choice of range
   // -pi/2 <= beta - alpha_h <= pi/2
   // matters
   gm2calc::thdm::Gauge_basis basis;
   basis.yukawa_type = yukawa_type;
   basis.lambda << 0.26249, 0.23993, 2.09923, -1.27781, -0.71038, 0.0, 0.0;
   basis.tan_beta = 3.0;
   basis.m122 = sqr(200.0);
   basis.zeta_u = 5;
   basis.zeta_d = 6;
   basis.zeta_l = 7;
   basis.Pi_u = 0.2*decltype(basis.Pi_u)::Identity();
   basis.Pi_d = 0.3*decltype(basis.Pi_d)::Identity();
   basis.Pi_l = 0.4*decltype(basis.Pi_l)::Identity();

   gm2calc::THDM model(basis);

   CHECK(model.get_MVG() == 0.0);
   CHECK(model.get_MVP() == 0.0);
   CHECK_CLOSE(model.get_MVZ(), model.get_sm().get_mz(), eps);
   CHECK_CLOSE(model.get_MVWm(), model.get_sm().get_mw(), eps);

   const double m122 = model.get_m122();
   const double tb = model.get_tan_beta();
   const double ctb = 1./tb;
   const double v_sqr = model.get_v_sqr();
   const double sb = tb/std::sqrt(1.0 + sqr(tb));
   const double cb = 1./std::sqrt(1.0 + sqr(tb));
   const double s2b = 2*sb*cb;
   const double sb2 = sqr(sb);
   const double cb2 = sqr(cb);
   const double s3b = 3*sb - 4*sb*sb2;
   const double c3b = 4*cb*cb2 - 3*cb;
   const double c2b = cb2 - sb2;
   const double l1 = model.get_lambda1();
   const double l2 = model.get_lambda2();
   const double l3 = model.get_lambda3();
   const double l4 = model.get_lambda4();
   const double l5 = model.get_lambda5();
   const double l6 = model.get_lambda6();
   const double l7 = model.get_lambda7();

   // CP-odd Higgs boson
   const double mA2 = m122/sb/cb - 0.5*v_sqr*(2*l5 + l6*ctb + l7*tb);

   CHECK_CLOSE(model.get_MAh(0), model.get_MVZ(), eps);
   CHECK_CLOSE(model.get_MAh(1), std::sqrt(mA2), eps);

   // charged Higgs boson
   const double mHp2 = mA2 + 0.5*v_sqr*(l5 - l4);

   CHECK_CLOSE(model.get_MHm(0), model.get_MVWm(), eps);
   CHECK_CLOSE(model.get_MHm(1), std::sqrt(mHp2), eps);

   // CP-even Higgs bosons
   const double M112 =  mA2*sb2 + v_sqr*(l1*cb2 + 2*l6*sb*cb + l5*sb2);
   const double M122 = -mA2*sb*cb + v_sqr*((l3 + l4)*sb*cb+l6*cb2 + l7*sb2);
   const double M222 =  mA2*cb2 + v_sqr*(l2*sb2 + 2*l7*sb*cb + l5*cb2);
   const double mh2 = 0.5*(M112 + M222 - std::sqrt(sqr(M112 - M222) + 4*sqr(M122)));
   const double mH2 = 0.5*(M112 + M222 + std::sqrt(sqr(M112 - M222) + 4*sqr(M122)));

   CHECK_CLOSE(model.get_Mhh(0), std::sqrt(mh2), eps);
   CHECK_CLOSE(model.get_Mhh(1), std::sqrt(mH2), eps);

   // CP-even Higgs mixing angle alpha_h
   const double l345 = l3 + l4 + l5;
   const double lhat = 0.5*s2b*(l1*cb2 - l2*sb2 - l345*c2b) - l6*cb*c3b - l7*sb*s3b;
   const double lA = c2b*(l1*cb2 - l2*sb2) + l345*s2b*s2b - l5 + 2*l6*cb*s3b - 2*l7*sb*c3b;
   const double s2ba = 2.*lhat*v_sqr;
   const double c2ba = -(mA2 - lA*v_sqr);
   const double bma = 0.5*std::atan2(s2ba, c2ba);
   const double alpha_h = model.get_beta() - bma;

   CHECK_CLOSE(model.get_alpha_h(), alpha_h, eps);
   CHECK_CLOSE(model.get_eta(), pi/2 - bma, eps);

   // fermions: the singular value decomposition of the Yukawa matrices
   // determines all masses with an absolute accuracy of the order
   // eps*(largest mass)
   const auto& sm = model.get_sm();
   for (int i = 0; i < 3; ++i) {
      CHECK_CLOSE_ABS(model.get_MFu(i), sm.get_mu(i), eps*sm.get_mu(2));
      CHECK_CLOSE_ABS(model.get_MFd(i), sm.get_md(i), eps*sm.get_md(2));
      CHECK_CLOSE_ABS(model.get_MFe(i), sm.get_ml(i), eps*sm.get_ml(2));
   }
   CHECK_CLOSE(model.get_MFv(0), 0.0, eps);
   CHECK_CLOSE(model.get_MFv(1), 0.0, eps);
   CHECK_CLOSE(model.get_MFv(2), 0.0, eps);

   // CKM matrix
   const Eigen::Matrix<std::complex<double>,3,3> ckm_input = model.get_sm().get_ckm();
   const Eigen::Matrix<std::complex<double>,3,3> ckm_output = model.get_Vu() * model.get_Vd().adjoint();

   CHECK( (ckm_input - ckm_output).cwiseAbs().maxCoeff() < eps );
}


TEST_CASE("tree-level-spectrum")
{
   test_tree_level_spectrum(gm2calc::thdm::Yukawa_type::type_1);
   test_tree_level_spectrum(gm2calc::thdm::Yukawa_type::type_2);
   test_tree_level_spectrum(gm2calc::thdm::Yukawa_type::type_X);
   test_tree_level_spectrum(gm2calc::thdm::Yukawa_type::type_Y);
   test_tree_level_spectrum(gm2calc::thdm::Yukawa_type::aligned);
   test_tree_level_spectrum(gm2calc::thdm::Yukawa_type::general);
}


TEST_CASE("tree-level-spectrum-with-tachyons")
{
   gm2calc::thdm::Gauge_basis basis;
   basis.lambda << -0.1, -0.2, 0, 0, 0, 0, 0;
   basis.tan_beta = 20;
   basis.m122 = sqr(200);

   REQUIRE_THROWS(gm2calc::THDM(basis));
}


TEST_CASE("tree-level-spectrum-with-tachyons-force-output")
{
   gm2calc::thdm::Gauge_basis basis;
   basis.lambda << -0.1, -0.2, 0, 0, 0, 0, 0;
   basis.tan_beta = 20;
   basis.m122 = sqr(200);

   gm2calc::thdm::Config config;
   config.force_output = true;

   gm2calc::THDM model(basis, gm2calc::SM{}, config);
   const auto& problems = model.get_problems();

   CHECK(problems.have_problem());
   CHECK(problems.have_tachyon());
   CHECK(!problems.have_warning());
   CHECK(problems.get_warnings().empty());

   const std::string str = problems.get_problems();
   INFO(str);
   CHECK(str.find("Problem: ") == 0);
   CHECK(str.find("tachyon") != std::string::npos);

   std::ostringstream ostr;
   ostr << problems;
   CHECK(ostr.str() == str);

   gm2calc::THDM_problems copy(problems);
   copy.clear();
   CHECK(!copy.have_problem());
   CHECK(copy.get_problems().empty());

   // m122 < 0 leads to tachyonic A and H+
   basis.lambda << 0.26, 0.26, 0.5, 0, 0, 0, 0;
   basis.m122 = -sqr(200);

   gm2calc::THDM model2(basis, gm2calc::SM{}, config);
   const std::string str2 = model2.get_problems().get_problems();
   INFO(str2);
   CHECK(str2.find("tachyon, ") != std::string::npos);
}


// Invalid input parameters are rejected with an exception, unless
// force_output is set.
TEST_CASE("invalid_input")
{
   gm2calc::thdm::Config config;

   const auto valid_mass_basis = [] {
      gm2calc::thdm::Mass_basis basis;
      basis.mh = 125;
      basis.mH = 400;
      basis.mA = 420;
      basis.mHp = 440;
      basis.sin_beta_minus_alpha = 0.999;
      basis.tan_beta = 3;
      basis.m122 = 4000;
      return basis;
   };

   const std::function<void(gm2calc::thdm::Mass_basis&)> invalid_mass_basis[] = {
      [] (auto& b) { b.mh = 500; },                     // mh > mH
      [] (auto& b) { b.tan_beta = 0; },
      [] (auto& b) { b.tan_beta = -1; },
      [] (auto& b) { b.sin_beta_minus_alpha = 1.001; },
      [] (auto& b) { b.sin_beta_minus_alpha = -1.001; },
      [] (auto& b) { b.mh = -1; },
      [] (auto& b) { b.mH = -1; b.mh = -2; },           // keep mh <= mH
      [] (auto& b) { b.mA = -1; },
      [] (auto& b) { b.mHp = -1; },
   };

   REQUIRE_NOTHROW(gm2calc::THDM(valid_mass_basis(), gm2calc::SM{}, config));

   int i = 0;
   for (const auto& make_invalid: invalid_mass_basis) {
      INFO("invalid mass basis " << i++);
      auto basis = valid_mass_basis();
      make_invalid(basis);

      config.force_output = false;
      CHECK_THROWS_AS(gm2calc::THDM(basis, gm2calc::SM{}, config), gm2calc::EInvalidInput);

      config.force_output = true;
      CHECK_NOTHROW(gm2calc::THDM(basis, gm2calc::SM{}, config));
   }

   // invalid SM input parameters
   const std::function<void(gm2calc::SM&)> invalid_sm[] = {
      [] (auto& sm) { sm.set_alpha_em_mz(0); },
      [] (auto& sm) { sm.set_alpha_em_mz(-0.01); },
      [] (auto& sm) { sm.set_mz(0); },
      [] (auto& sm) { sm.set_mw(0); },
      [] (auto& sm) { sm.set_mz(50); },                // MZ < MW
      [] (auto& sm) { sm.set_mh(0); },
      [] (auto& sm) { sm.set_mu(2, 0); },              // mt = 0
      [] (auto& sm) { sm.set_md(2, 0); },              // mb = 0
      [] (auto& sm) { sm.set_ml(1, 0); },              // m_mu = 0
      [] (auto& sm) { sm.set_ml(2, -1); },             // m_tau < 0
      [] (auto& sm) { sm.set_mu(0, -1e-3); },          // m_u < 0
   };

   i = 0;
   for (const auto& make_invalid: invalid_sm) {
      INFO("invalid SM input " << i++);
      gm2calc::SM sm;
      make_invalid(sm);

      config.force_output = false;
      CHECK_THROWS_AS(gm2calc::THDM(valid_mass_basis(), sm, config), gm2calc::EInvalidInput);

      config.force_output = true;
      CHECK_NOTHROW(gm2calc::THDM(valid_mass_basis(), sm, config));
   }

   gm2calc::thdm::Gauge_basis gauge_basis;
   gauge_basis.lambda << 0.26, 0.26, 0.5, 0, 0, 0, 0;
   gauge_basis.m122 = sqr(200);

   {
      gm2calc::SM sm;
      sm.set_mz(0);
      config.force_output = false;
      CHECK_THROWS_AS(gm2calc::THDM(gauge_basis, sm, config), gm2calc::EInvalidInput);
   }

   for (const double tb: {0.0, -1.0}) {
      INFO("tan(beta) = " << tb);
      gauge_basis.tan_beta = tb;

      config.force_output = false;
      CHECK_THROWS_AS(gm2calc::THDM(gauge_basis, gm2calc::SM{}, config), gm2calc::EInvalidInput);

      config.force_output = true;
      CHECK_NOTHROW(gm2calc::THDM(gauge_basis, gm2calc::SM{}, config));
   }
}


// This test ensures that the Goldstone bosons are always at the first
// position (index 0) in the MAh and MHm multiplets, even if they are
// heavier than the corresponding Higgs bosons.
TEST_CASE("test_light_Higgs_spectrum")
{
   const double eps = 1e-14;
   const double tb = 2.0;
   const double v = 245.0;

   gm2calc::THDM_mass_eigenstates model;
   model.set_tan_beta_and_v(tb, v);
   model.set_alpha_em_and_cw(1.0/137.0, 80.0/91.0);
   model.set_lambda1(0.0);
   model.set_lambda2(0.0);
   model.set_lambda3(0.0);
   model.set_lambda4(0.0);
   model.set_lambda5(0.0);
   model.set_lambda6(0.0);
   model.set_lambda7(0.0);
   model.set_m122(0.1);
   model.calculate_MSbar_masses();

   // Higgs bosons are lighter than W and Z
   CHECK_LT(model.get_MAh(1), model.get_MVZ());
   CHECK_LT(model.get_MHm(1), model.get_MVWm());
   // Goldstone bosons are at position 0
   CHECK_CLOSE(model.get_MAh(0), model.get_MVZ(), eps);
   CHECK_CLOSE(model.get_MHm(0), model.get_MVWm(), eps);
}


TEST_CASE("general_basis")
{
   const double eps = 1e-14;

   gm2calc::thdm::Gauge_basis basis;
   basis.lambda << 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1;
   basis.tan_beta = 20;
   basis.m122 = sqr(200);

   // initialize using the basis
   gm2calc::THDM model2(basis);

   // initialize by hand
   gm2calc::THDM_mass_eigenstates model1;
   model1.set_tan_beta_and_v(basis.tan_beta, model2.get_sm().get_v());
   model1.set_alpha_em_and_cw(model2.get_sm().get_alpha_em_mz(), model2.get_sm().get_mw()/model2.get_sm().get_mz());
   model1.set_lambda1(basis.lambda(0));
   model1.set_lambda2(basis.lambda(1));
   model1.set_lambda3(basis.lambda(2));
   model1.set_lambda4(basis.lambda(3));
   model1.set_lambda5(basis.lambda(4));
   model1.set_lambda6(basis.lambda(5));
   model1.set_lambda7(basis.lambda(6));
   model1.set_m122(basis.m122);
   model1.calculate_MSbar_masses();

   CHECK_CLOSE(model1.get_Mhh(0), model2.get_Mhh(0), eps);
   CHECK_CLOSE(model1.get_Mhh(1), model2.get_Mhh(1), eps);
   CHECK_CLOSE(model1.get_MAh(1), model2.get_MAh(1), eps);
   CHECK_CLOSE(model1.get_MHm(1), model2.get_MHm(1), eps);
}


TEST_CASE("physical_basis")
{
   const double eps = 1e-14;

   gm2calc::thdm::Mass_basis basis;
   basis.mh = 125;
   basis.mH = 400;
   basis.mA = 420;
   basis.mHp = 440;
   basis.sin_beta_minus_alpha = 0.999;
   basis.lambda_6 = 0.1;
   basis.lambda_7 = 0.2;
   basis.tan_beta = 3;
   basis.m122 = 4000;

   // initialize using the basis
   gm2calc::THDM model2(basis);

   // initialize by hand
   gm2calc::THDM_mass_eigenstates model1;
   model1.set_g1(model2.get_g1());
   model1.set_g2(model2.get_g2());
   model1.set_v1(model2.get_v1());
   model1.set_v2(model2.get_v2());
   model1.set_lambda1(model2.get_lambda1());
   model1.set_lambda2(model2.get_lambda2());
   model1.set_lambda3(model2.get_lambda3());
   model1.set_lambda4(model2.get_lambda4());
   model1.set_lambda5(model2.get_lambda5());
   model1.set_lambda6(model2.get_lambda6());
   model1.set_lambda7(model2.get_lambda7());
   model1.set_m122(basis.m122);
   // recalculate mass spectrum from Lagrangian parameters
   model1.calculate_MSbar_masses();
   CHECK(!model1.get_problems().have_problem());

   CHECK_CLOSE(model1.get_Mhh(0), basis.mh, eps);
   CHECK_CLOSE(model1.get_Mhh(1), basis.mH, eps);
   CHECK_CLOSE(model1.get_MAh(1), basis.mA, eps);
   CHECK_CLOSE(model1.get_MHm(1), basis.mHp, eps);

   CHECK_CLOSE(model1.get_Mhh(0), model2.get_Mhh(0), eps);
   CHECK_CLOSE(model1.get_Mhh(1), model2.get_Mhh(1), eps);
   CHECK_CLOSE(model1.get_MAh(1), model2.get_MAh(1), eps);
   CHECK_CLOSE(model1.get_MHm(1), model2.get_MHm(1), eps);
}


TEST_CASE("2HDMC-demo-point")
{
   gm2calc::thdm::Gauge_basis basis;
   basis.lambda << 4.81665, 0.23993, 2.09923, -1.27781, -0.71038, 0.0, 0.0;
   basis.tan_beta = 3.0;
   basis.m122 = sqr(200.0);

   gm2calc::THDM model(basis);

   const auto amu1L = gm2calc::calculate_amu_1loop(model);
   // const auto amu2L = gm2calc::calculate_amu_2loop(model);

   // Notes on the 2HDMC result:
   // * the 1- and 2-loop SM Higgs contributions are not subtracted
   // * at 2-loop only the ferimonic Barr-Zee contributions from
   //   neutral Higgs bosons are implemented

   const auto amu1LSM = 2.08436e-14;

   CHECK_CLOSE((amu1L + amu1LSM)*1e14, 1.95524, 0.05);
   // CHECK_CLOSE(amu2L*1e14, -6.80278, 0.05);
}


TEST_CASE("test-point-GAMBIT")
{
   gm2calc::thdm::Gauge_basis basis;
   basis.yukawa_type = gm2calc::thdm::Yukawa_type::general;
   basis.lambda <<  2.02924518279587396,
                    0.25812066515822629,
                    0.81575007334344507,
                    0.43433870128700558,
                   -0.55866546170766029,
                    0.0,
                    0.0;
   basis.tan_beta = 20.0;
   basis.m122 = 1428;
   basis.Pi_l(1,1) = 0.1;

   gm2calc::thdm::Config config;
   config.running_couplings = false;

   gm2calc::SM sm;
   sm.set_alpha_em_mz(1.0/132.23323);
   sm.set_ckm_from_wolfenstein(0, 0, 0, 0);

   gm2calc::THDM model(basis, sm, config);

   const auto amu1L = gm2calc::calculate_amu_1loop(model);
   const auto amu2L = gm2calc::calculate_amu_2loop_fermionic(model);

   CHECK_CLOSE(amu1L*1e8, 6.9952544, 1e-7);
   CHECK_CLOSE(amu2L*1e8, 265.56157, 1e-7);
}


TEST_CASE("test-point-GAMBIT-real-CKM")
{
   gm2calc::thdm::Gauge_basis basis;
   basis.yukawa_type = gm2calc::thdm::Yukawa_type::general;
   basis.lambda <<  2.02924518279587396,
                    0.25812066515822629,
                    0.81575007334344507,
                    0.43433870128700558,
                   -0.55866546170766029,
                    0.0,
                    0.0;
   basis.tan_beta = 20.0;
   basis.m122 = 1428;
   basis.Pi_l(1,1) = 0.1;

   Eigen::Matrix<std::complex<double>,3,3> ckm;
   ckm << 0.97383946649250375, 0.22720257917454678, 0.003959989650152115,
         -0.22716464426353369, 0.97294117488820131, 0.042210124422804286,
          0.0057374121533755448, -0.04200545468865001, 0.99910090775565907;

   // check unitarity of CKM matrix
   {
      const double eps = 10*std::numeric_limits<double>::epsilon();
      const Eigen::Matrix<std::complex<double>,3,3> unit = Eigen::Matrix<std::complex<double>,3,3>::Identity();
      const Eigen::Matrix<std::complex<double>,3,3> cca = ckm * ckm.adjoint();
      const double max_diff = (cca - unit).cwiseAbs().maxCoeff();
      CHECK(max_diff <= eps);
   }

   gm2calc::thdm::Config config;
   config.running_couplings = false;

   gm2calc::SM sm;
   sm.set_alpha_em_mz(1.0/132.23323);
   sm.set_ckm(ckm);

   gm2calc::THDM model(basis, sm, config);

   const auto amu1L = gm2calc::calculate_amu_1loop(model);
   const auto amu2L = gm2calc::calculate_amu_2loop_fermionic(model);

   // effect of CKM mixing in 2-loop fermionic Barr-Zee charged Higgs contribution
   const auto ckm_mixing_charged_higgs = 0.084792223;

   CHECK_CLOSE(amu1L*1e8, 6.9952544, 1e-7);
   CHECK_CLOSE(amu2L*1e8, 265.47676 + ckm_mixing_charged_higgs, 1e-8);
}


TEST_CASE("test-point-GAMBIT-complex-CKM")
{
   gm2calc::thdm::Gauge_basis basis;
   basis.yukawa_type = gm2calc::thdm::Yukawa_type::general;
   basis.lambda <<  2.02924518279587396,
                    0.25812066515822629,
                    0.81575007334344507,
                    0.43433870128700558,
                   -0.55866546170766029,
                    0.0,
                    0.0;
   basis.tan_beta = 20.0;
   basis.m122 = 1428;
   basis.Pi_u << 0.0, 0.0, 0.0, 0.0, 0.3, 0.05, 0.0, 0.05, 0.3;
   basis.Pi_d << 0.0, 0.0, 0.0, 0.0, 0.2, 0.03, 0.0, 0.03, 0.2;
   basis.Pi_l << 0.0, 0.0, 0.0, 0.0, 0.1, 0.01, 0.0, 0.01, 0.1;

   Eigen::Matrix<std::complex<double>,3,3> ckm;
   ckm << 1.0, 0.22537, std::complex<double>(0.0010901809,-0.0032891784),
         -0.22537, 1.0, 0.041344392,
         std::complex<double>(0.0082276048,-0.0032891784), -0.041344392, 1.0;

   gm2calc::thdm::Config config;
   config.running_couplings = false;

   gm2calc::SM sm;
   sm.set_alpha_em_mz(1.0/132.23323);
   sm.set_ckm(ckm);

   gm2calc::THDM model(basis, sm, config);

   // const auto amu2L = gm2calc::calculate_amu_2loop_fermionic(model);

   // CHECK_CLOSE(amu2L*1e8, 173.724, 1e-6);
}


namespace {

/**
 * Returns the 2-loop fermionic Barr-Zee contributions with a photon
 * and a neutral Higgs boson (h, H, A) connecting to the muon line,
 * without subtraction of the SM contribution.
 *
 * The contributions with a Z boson are proportional to the vector
 * coupling of the muon g_V^l = T_3^l/2 - Q_l s_W^2 = -1/4 + s_W^2,
 * see fSZ() in src/THDM/gm2_2loop_F.cpp.  They vanish for s_W^2 =
 * 1/4, which is achieved by modifying MZ.  The photonic contributions
 * do not depend on MW and MZ for fixed Yukawa couplings, because the
 * product of the prefactor and v^2 is alpha_em mm^2/(4 Pi^3).
 *
 * The SM contribution is not subtracted, because the SM Yukawa
 * couplings in THDM_F_parameters are zero by default.
 */
double amu2L_F_neutral_photonic(const gm2calc::THDM& model)
{
   gm2calc::thdm::THDM_F_parameters pars;
   pars.alpha_em = model.get_alpha_em();
   pars.mm = model.get_MFe(1);
   pars.mw = model.get_MVWm();
   pars.mz = pars.mw/std::sqrt(0.75); // s_W^2 = 1/4
   pars.mhSM = model.get_sm().get_mh();
   pars.mA = model.get_MAh(1);
   pars.mHp = model.get_MHm(1);
   pars.mh = model.get_Mhh();
   pars.ml = model.get_MFe();
   pars.mu = model.get_MFu();
   pars.md = model.get_MFd();
   pars.yuh = model.get_yuh();
   pars.yuH = model.get_yuH();
   pars.yuA = model.get_yuA();
   pars.ydh = model.get_ydh();
   pars.ydH = model.get_ydH();
   pars.ydA = model.get_ydA();
   pars.ylh = model.get_ylh();
   pars.ylH = model.get_ylH();
   pars.ylA = model.get_ylA();

   return gm2calc::thdm::amu2L_F_neutral(pars);
}

} // anonymous namespace


// This test compares the 1-loop and 2-loop fermionic contributions
// to 2HDMC 1.8.0, see test/data/2HDMC/README.md for the generation
// of the data.  2HDMC includes the following 2-loop contributions:
// 2-loop fermionic Barr-Zee diagrams with only a photon and neutral
// Higgs bosons connecting to the muon line, without subtraction of
// the SM Higgs contribution.  I.e. the following contributions are
// missing in 2HDMC:
//
// * 2-loop bosonic contributions
// * 2-loop fermionic contributions with a Z connecting to the muon line
// * 2-loop fermionic contributions with a charged Higgs connecting to the muon line
//
// For the data, the running of all quark masses has been disabled in
// 2HDMC.
TEST_CASE("2HDMC-mA-scan-no-running")
{
   const auto data = gm2calc::test::read_from_file<double>(
      std::string(TEST_DATA_DIR) + PATH_SEPARATOR + "2HDMC" +
      PATH_SEPARATOR + "2HDMC-scan-mA-no-running.txt");

   gm2calc::thdm::Config config;
   config.running_couplings = false;

   gm2calc::SM sm;
   sm.set_alpha_em_mz(1.0/127.934);
   sm.set_mu(2, 172.5);
   sm.set_mu(1, 1.42);
   sm.set_md(1, 0.1); // strange quark mass in 2HDMC
   sm.set_md(2, 4.75);
   sm.set_ml(2, 1.77684);

   // SM Higgs 1-loop contribution in GM2Calc (mhSM = 125.09 GeV),
   // which is subtracted in gm2calc::calculate_amu_1loop()
   const double amu1LSM = 2.2334814296705501e-14;

   // 2HDMC uses v = (sqrt(2)*G_F)^(-1/2) with G_F = 1.16637e-5 in the
   // muon Yukawa couplings, GM2Calc uses v = 2*MW/g2 with g2
   // determined from alpha(MZ), MW and MZ.  Thus, the 1-loop
   // contributions differ by the factor (v_GF/v)^2 = 1.034.  The
   // same factor applies to the 2-loop contributions.
   const double GF_2HDMC = 1.16637e-5;
   const double v_ratio_sqr = 1/(std::sqrt(2.0)*GF_2HDMC*sqr(sm.get_v()));

   for (const auto& p: data) {
      const auto mA = p.at(0);

      gm2calc::thdm::Mass_basis basis;
      basis.mh = 125;
      basis.mH = 400;
      basis.mA = mA;
      basis.mHp = 440;
      basis.sin_beta_minus_alpha = 0.999;
      basis.lambda_6 = 0;
      basis.lambda_7 = 0;
      basis.tan_beta = 3;
      basis.m122 = 40000;

      gm2calc::THDM model(basis, sm, config);

      INFO("mA = " << mA);

      const auto amu1L = gm2calc::calculate_amu_1loop(model);
      const auto amu2LF = amu2L_F_neutral_photonic(model);
      const auto amu1L2HDMC = p.at(1);
      const auto amu2L2HDMC = p.at(2);

      // The 2HDMC data contain only half of the charged Higgs 1-loop
      // contribution
      //
      //    amu1L(H+) = -mm^2/(8 Pi^2 v^2) tan(beta)^2 mm^2/mHp^2/6
      //
      // (leading order in mm^2/mHp^2, type II), which GM2Calc agrees
      // with.
      const double mm = model.get_sm().get_ml(1);
      const double amu1LHp = -sqr(mm/(2*pi*sm.get_v()))/2
         *sqr(basis.tan_beta)*sqr(mm/basis.mHp)/6;

      // 2HDMC contains the full 2HDM h contribution, GM2Calc only its
      // deviation from the SM.  Close to the zero of amu1L (mA ~ 290
      // GeV) the deviation is compared to the size of the individual
      // contributions, |amu1LSM|.
      CHECK_CLOSE_REL_ABS((amu1L + amu1LSM - 0.5*amu1LHp)/amu1LSM,
                          v_ratio_sqr*amu1L2HDMC/amu1LSM, 1e-5, 1e-5);

      // 2HDMC omits fermions with masses below 1 MeV (u, d, e), which
      // contribute O(1e-17) in GM2Calc.  Close to the zero of amu2LF
      // (mA ~ 490 GeV) an absolute deviation of 1e-16 is accepted.
      CHECK_CLOSE_REL_ABS(amu2LF*1e12, v_ratio_sqr*amu2L2HDMC*1e12, 1e-5, 1e-4);
   }
}


// This test compares the 2-loop fermionic contributions to 2HDMC.
// 2HDMC includes the following contributions: 2-loop fermionic
// Barr-Zee diagrams with only a photon and neutral Higgs bosons
// connecting to the muon line.  I.e. the following contributions are
// missing in 2HDMC:
//
// * 2-loop bosonic contributions
// * 2-loop fermionic contributions with a Z connecting to the muon line
// * 2-loop fermionic contributions with a charged Higgs connecting to the muon line
//
// Furhermore, 2HDMC does not subtract the SM Higgs contribution.
//
// Note: The data cannot be reproduced with 2HDMC 1.8.0, which yields
// values that deviate by 3e-14 to 6e-14.  The data were probably
// generated with an older version of 2HDMC.  Due to the different
// treatment of the running quark masses, this test is only a rough
// plausibility check.
TEST_CASE("2HDMC-mA-scan-with-running")
{
   const auto data = gm2calc::test::read_from_file<double>(
      std::string(TEST_DATA_DIR) + PATH_SEPARATOR + "2HDMC" +
      PATH_SEPARATOR + "2HDMC-scan-mA-with-running.txt");

   gm2calc::thdm::Config config;
   config.running_couplings = true;

   gm2calc::SM sm;
   sm.set_alpha_em_mz(1.0/127.934);
   sm.set_mu(2, 172.5);
   sm.set_mu(1, 1.42);
   sm.set_md(2, 4.75);
   sm.set_ml(2, 1.77684);

   const double amu1LSM = 2.2334814296705501e-14;
   const double amu2LSM = -1.6238779726206562e-11; // with running Yukawa couplings at Q = mhSM
   const double amu2LCharged = 8.1484174579402084e-12;

   for (const auto& p: data) {
      const auto mA = p.at(0);

      gm2calc::thdm::Mass_basis basis;
      basis.mh = 125;
      basis.mH = 400;
      basis.mA = mA;
      basis.mHp = 440;
      basis.sin_beta_minus_alpha = 0.999;
      basis.lambda_6 = 0;
      basis.lambda_7 = 0;
      basis.tan_beta = 3;
      basis.m122 = 40000;

      gm2calc::THDM model(basis, sm, config);

      INFO("mA = " << mA);

      const auto amuGM2Calc = gm2calc::calculate_amu_1loop(model)
                            + gm2calc::calculate_amu_2loop_fermionic(model);
      const auto amu2HDMC = p.at(1) + amu2LCharged - amu1LSM - amu2LSM;

      // The deviation stems from the different definitions of the
      // running quark masses in the Yukawa couplings: GM2Calc uses
      // mt(Q) from 1-loop QCD running at Q = mA, while the loop
      // functions are evaluated with the pole mass.  For mA > 250
      // the effect of the running (difference between the results
      // with and without running) is around 1.55 times larger in
      // GM2Calc than in 2HDMC.  This leads to a deviation that grows
      // smoothly with mA, from 0.7% at mA = 100 to -3.3% at mA = 500.
      // Without running couplings, both codes agree within 0.2% for
      // mA > 300, see test 2HDMC-mA-scan-no-running.
      //
      // Note: The SM contribution is subtracted on both sides in the
      // same way and cancels in the absolute deviation.  It only
      // affects the denominator of the relative deviation.
      if (mA < 200) {
         CHECK_CLOSE(amuGM2Calc*1e13, amu2HDMC*1e13, 0.02);
      } else if (mA < 430) {
         CHECK_CLOSE(amuGM2Calc*1e13, amu2HDMC*1e13, 0.035);
      } else {
         CHECK_CLOSE(amuGM2Calc*1e13, amu2HDMC*1e13, 0.04);
      }
   }
}


// This test checks that the input parametrization with Pi_f is
// equivalent the input parametrization with Delta_f.
TEST_CASE("parametrizations")
{
   gm2calc::SM sm;
   sm.set_ckm(Eigen::Matrix<double,3,3>::Identity());

   const double v = sm.get_v();
   const Eigen::Matrix<double,3,3> mu = sm.get_mu().asDiagonal();
   const Eigen::Matrix<double,3,3> md = sm.get_md().asDiagonal();
   const Eigen::Matrix<double,3,3> ml = sm.get_ml().asDiagonal();
   const double mh = 125;
   const double mH = 400;
   const double mA = 420;
   const double mHp = 440;
   const double sin_beta_minus_alpha = 0.995;
   const double lambda_6 = 0.1;
   const double lambda_7 = 0.2;
   const double tan_beta = 3;
   const double cos_beta = 1/std::sqrt(1 + tan_beta*tan_beta);
   const double m122 = 40000;
   const double zeta_u = 10;
   const double zeta_d = 20;
   const double zeta_l = 30;
   const Eigen::Matrix<double,3,3> Delta_u((Eigen::Matrix<double,3,3>() << 1, 2, 3, 4, 5, 6, 7, 8, 9).finished());
   const Eigen::Matrix<double,3,3> Delta_d(2.0*Delta_u);
   const Eigen::Matrix<double,3,3> Delta_l(3.0*Delta_u);

   gm2calc::thdm::Config config;
   config.running_couplings = false;

   gm2calc::thdm::Mass_basis aligned_basis;
   aligned_basis.yukawa_type = gm2calc::thdm::Yukawa_type::aligned;
   aligned_basis.mh = mh;
   aligned_basis.mH = mH;
   aligned_basis.mA = mA;
   aligned_basis.mHp = mHp;
   aligned_basis.sin_beta_minus_alpha = sin_beta_minus_alpha;
   aligned_basis.lambda_6 = lambda_6;
   aligned_basis.lambda_7 = lambda_7;
   aligned_basis.tan_beta = tan_beta;
   aligned_basis.m122 = m122;
   aligned_basis.zeta_u = zeta_u;
   aligned_basis.zeta_d = zeta_d;
   aligned_basis.zeta_l = zeta_l;
   aligned_basis.Delta_u = Delta_u;
   aligned_basis.Delta_d = Delta_d;
   aligned_basis.Delta_l = Delta_l;

   gm2calc::thdm::Mass_basis general_basis;
   general_basis.yukawa_type = gm2calc::thdm::Yukawa_type::general;
   general_basis.mh = mh;
   general_basis.mH = mH;
   general_basis.mA = mA;
   general_basis.mHp = mHp;
   general_basis.sin_beta_minus_alpha = sin_beta_minus_alpha;
   general_basis.lambda_6 = lambda_6;
   general_basis.lambda_7 = lambda_7;
   general_basis.tan_beta = tan_beta;
   general_basis.m122 = m122;
   general_basis.zeta_u = zeta_u;
   general_basis.zeta_d = zeta_d;
   general_basis.zeta_l = zeta_l;
   // change parametrization: Input Pi_f instead of Delta_f
   general_basis.Pi_u = cos_beta*(std::sqrt(2.0)*mu/v*(zeta_u + tan_beta) + Delta_u);
   general_basis.Pi_d = cos_beta*(std::sqrt(2.0)*md/v*(zeta_d + tan_beta) + Delta_d);
   general_basis.Pi_l = cos_beta*(std::sqrt(2.0)*ml/v*(zeta_l + tan_beta) + Delta_l);

   const gm2calc::THDM aligned_thdm(aligned_basis, sm, config);
   const gm2calc::THDM general_thdm(general_basis, sm, config);

   const double aligned_amu = gm2calc::calculate_amu_1loop(aligned_thdm)
                            + gm2calc::calculate_amu_2loop_fermionic(aligned_thdm);
   const double general_amu = gm2calc::calculate_amu_1loop(general_thdm)
                            + gm2calc::calculate_amu_2loop_fermionic(general_thdm);

   CHECK_CLOSE(aligned_amu*1e10, general_amu*1e10, 1e-10);
}


double calc_amu_for_type(gm2calc::thdm::Yukawa_type yukawa_type, double tan_beta,
                         double zeta_u, double zeta_d, double zeta_l)
{
   gm2calc::thdm::Mass_basis basis;
   basis.yukawa_type = yukawa_type;
   basis.mh = 125;
   basis.mH = 400;
   basis.mA = 420;
   basis.mHp = 440;
   basis.sin_beta_minus_alpha = 0.995;
   basis.tan_beta = tan_beta;
   basis.m122 = 200*200;
   basis.zeta_u = zeta_u;
   basis.zeta_d = zeta_d;
   basis.zeta_l = zeta_l;

   const gm2calc::THDM thdm(basis);

   return gm2calc::calculate_amu_1loop(thdm) + gm2calc::calculate_amu_2loop(thdm);
}


// This test checks that the type I, II, X, Y models are special cases
// of the aligned THDM for specific choices of the zeta_f.
TEST_CASE("alignment_limits")
{
   const double eps = 1e-13;
   const double tan_beta = 3;
   const double cot_beta = 1/tan_beta;

   {
      const auto type_1  = calc_amu_for_type(gm2calc::thdm::Yukawa_type::type_1 , tan_beta, 0, 0, 0);
      const auto aligned = calc_amu_for_type(gm2calc::thdm::Yukawa_type::aligned, tan_beta, cot_beta, cot_beta, cot_beta);
      CHECK_CLOSE(type_1*1e10, aligned*1e10, eps);
   }

   {
      const auto type_2  = calc_amu_for_type(gm2calc::thdm::Yukawa_type::type_2 , tan_beta, 0, 0, 0);
      const auto aligned = calc_amu_for_type(gm2calc::thdm::Yukawa_type::aligned, tan_beta, cot_beta, -tan_beta, -tan_beta);
      CHECK_CLOSE(type_2*1e10, aligned*1e10, eps);
   }

   {
      const auto type_X  = calc_amu_for_type(gm2calc::thdm::Yukawa_type::type_X , tan_beta, 0, 0, 0);
      const auto aligned = calc_amu_for_type(gm2calc::thdm::Yukawa_type::aligned, tan_beta, cot_beta, cot_beta, -tan_beta);
      CHECK_CLOSE(type_X*1e10, aligned*1e10, eps);
   }

   {
      const auto type_Y  = calc_amu_for_type(gm2calc::thdm::Yukawa_type::type_Y , tan_beta, 0, 0, 0);
      const auto aligned = calc_amu_for_type(gm2calc::thdm::Yukawa_type::aligned, tan_beta, cot_beta, -tan_beta, cot_beta);
      CHECK_CLOSE(type_Y*1e10, aligned*1e10, eps);
   }
}


gm2calc::THDM calc_point(double sin_beta_minus_alpha)
{
   gm2calc::thdm::Mass_basis basis;
   basis.yukawa_type = gm2calc::thdm::Yukawa_type::general;
   basis.mh = 125.09;
   basis.mH = 3485;
   basis.mA = 3485;
   basis.mHp = 3429;
   basis.sin_beta_minus_alpha = sin_beta_minus_alpha;
   basis.tan_beta = 0.98;
   basis.m122 = 5885476;
   basis.Pi_u << 0, 0, 0,
                 0, 1.15, -0.64,
                 0, -0.64, 0.60;
   basis.Pi_d << 0, 0, 0,
                 0, 0.10, 0.004,
                 0, 0.004, 0.017;
   basis.Pi_l << 0, 0, 0,
                 0, -0.04, 0.75,
                 0, 0.75, -0.36;

   return gm2calc::THDM(basis);
}


// tests that the value for sin(beta - alpha_h) returned by the model
// matches the input
void test_sin_beta_minus_alpha(double sin_beta_minus_alpha)
{
   const auto model = calc_point(sin_beta_minus_alpha);
   CHECK_CLOSE(model.get_sin_beta_minus_alpha(), sin_beta_minus_alpha, 1e-14);
}


// test stability of alpha_h when h and H are swapped
TEST_CASE("alpha_h_swapped")
{
   test_sin_beta_minus_alpha(1.0);    // order of h and H switched: (H, h)
   test_sin_beta_minus_alpha(0.9999); // normal ordering: (h, H)
}


TEST_CASE("print")
{
   std::cout << calc_point(0.99);
   std::cout << gm2calc::THDM_mass_eigenstates();
   std::cout << gm2calc::THDM_parameters();
}


// In the SM limit, sin(beta - alpha) = 1, mh = mhSM, with all other
// Higgs bosons decoupled, the 2-loop THDM contribution must vanish,
// independent of the definition of the fermion masses in the loops.
TEST_CASE("2-loop_SM_limit")
{
   const auto make_model = [] (double M, bool running) {
      gm2calc::thdm::Mass_basis basis;
      basis.yukawa_type = gm2calc::thdm::Yukawa_type::type_2;
      basis.mh = 125.09;
      basis.mH = M;
      basis.mA = M;
      basis.mHp = M;
      basis.sin_beta_minus_alpha = 1;
      basis.tan_beta = 1;
      // Lambda_5 v^2 = 2 mHp^2 + mh^2, such that g_{h,H+,H-} = 0
      basis.m122 = (2*M*M + sqr(basis.mh))/4;

      gm2calc::SM sm;
      sm.set_mh(basis.mh);

      gm2calc::thdm::Config config;
      config.running_couplings = running;

      return gm2calc::THDM(basis, sm, config);
   };

   for (const bool running: {false, true}) {
      INFO("running couplings: " << running);

      // the 2-loop contributions decouple as 1/M^2
      const auto model = make_model(1e6, running);
      CHECK(std::abs(gm2calc::calculate_amu_2loop_fermionic(model)) < 1e-15);
      CHECK(std::abs(gm2calc::calculate_amu_2loop_bosonic(model)) < 1e-16);
   }
}


// The general THDM with the Pi_f matrices (given in the basis of
// fermion mass eigenstates) set to their type II values must be
// identical to the type II THDM, also for a non-trivial CKM matrix.
TEST_CASE("general_THDM_type_2_limit")
{
   const double eps = 1e-14;

   gm2calc::SM sm;
   sm.set_ckm_from_wolfenstein(0.2250, 0.826, 0.159, 0.348);

   gm2calc::thdm::Config config;
   config.running_couplings = false;

   gm2calc::thdm::Mass_basis basis;
   basis.mh = 125;
   basis.mH = 400;
   basis.mA = 420;
   basis.mHp = 440;
   basis.sin_beta_minus_alpha = 0.99;
   basis.tan_beta = 3;
   basis.m122 = 40000;

   basis.yukawa_type = gm2calc::thdm::Yukawa_type::type_2;
   const gm2calc::THDM model_2(basis, sm, config);

   const double v2 = sm.get_v()*basis.tan_beta/std::sqrt(1 + sqr(basis.tan_beta));
   basis.yukawa_type = gm2calc::thdm::Yukawa_type::general;
   basis.Pi_u = (std::sqrt(2.0)/v2*sm.get_mu()).asDiagonal();
   const gm2calc::THDM model_g(basis, sm, config);

   // Yukawa matrices in the basis where M_d is diagonal
   CHECK((model_g.get_Pi_u() - model_2.get_Pi_u()).cwiseAbs().maxCoeff() < eps);
   CHECK((model_g.get_Gamma_u() - model_2.get_Gamma_u()).cwiseAbs().maxCoeff() < eps);

   // couplings to the Higgs bosons in the basis of mass eigenstates
   CHECK((model_g.get_yuh() - model_2.get_yuh()).cwiseAbs().maxCoeff() < eps);
   CHECK((model_g.get_yuA() - model_2.get_yuA()).cwiseAbs().maxCoeff() < eps);
   CHECK((model_g.get_yuHp() - model_2.get_yuHp()).cwiseAbs().maxCoeff() < eps);

   CHECK_CLOSE(gm2calc::calculate_amu_1loop(model_g), gm2calc::calculate_amu_1loop(model_2), 1e-12);
   // Note: the bosonic 2-loop contribution differs, because zeta_l = 0
   // is used for the general THDM in Pi parametrization
   CHECK_CLOSE(gm2calc::calculate_amu_2loop_fermionic(model_g), gm2calc::calculate_amu_2loop_fermionic(model_2), 1e-12);
}


namespace {

/// returns THDM_mass_eigenstates object with the parameters of a THDM
gm2calc::THDM_mass_eigenstates make_mass_eigenstates(const gm2calc::THDM& thdm)
{
   gm2calc::THDM_mass_eigenstates model;
   model.set_g1(thdm.get_g1());
   model.set_g2(thdm.get_g2());
   model.set_v1(thdm.get_v1());
   model.set_v2(thdm.get_v2());
   model.set_lambda1(thdm.get_lambda1());
   model.set_lambda2(thdm.get_lambda2());
   model.set_lambda3(thdm.get_lambda3());
   model.set_lambda4(thdm.get_lambda4());
   model.set_lambda5(thdm.get_lambda5());
   model.set_lambda6(thdm.get_lambda6());
   model.set_lambda7(thdm.get_lambda7());
   model.set_m122(thdm.get_m122());
   return model;
}

} // anonymous namespace


// solve_ewsb() fixes m112 and m222 by the tree-level EWSB equations.
TEST_CASE("ewsb")
{
   gm2calc::thdm::Gauge_basis basis;
   basis.lambda << 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1;
   basis.tan_beta = 3;
   basis.m122 = 40000;

   const gm2calc::THDM thdm(basis);
   auto model = make_mass_eigenstates(thdm);

   // scale of the individual terms in the EWSB equations
   const double v = std::hypot(model.get_v1(), model.get_v2());
   const double scale = std::abs(model.get_m122()*v) + std::abs(model.get_lambda1()*v*v*v);
   const double eps = 1e-14;

   CHECK(std::abs(model.get_ewsb_eq_hh_1()) > eps*scale);
   CHECK(std::abs(model.get_ewsb_eq_hh_2()) > eps*scale);

   CHECK(model.solve_ewsb() == 0);

   CHECK(std::abs(model.get_ewsb_eq_hh_1()) < eps*scale);
   CHECK(std::abs(model.get_ewsb_eq_hh_2()) < eps*scale);

   // same spectrum as the THDM, which solves the EWSB equations, too
   model.calculate_MSbar_masses();
   CHECK_CLOSE(model.get_Mhh(0), thdm.get_Mhh(0), 1e-13);
   CHECK_CLOSE(model.get_Mhh(1), thdm.get_Mhh(1), 1e-13);
   CHECK_CLOSE(model.get_MAh(1), thdm.get_MAh(1), 1e-13);
   CHECK_CLOSE(model.get_MHm(1), thdm.get_MHm(1), 1e-13);
}


TEST_CASE("set_tan_beta")
{
   gm2calc::thdm::Gauge_basis basis;
   basis.lambda << 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1;
   basis.tan_beta = 3;
   basis.m122 = 40000;

   gm2calc::THDM model(basis);
   const double v = model.get_v();

   model.set_tan_beta(10);

   CHECK_CLOSE(model.get_tan_beta(), 10.0, 1e-15);
   CHECK_CLOSE(model.get_v2()/model.get_v1(), 10.0, 1e-15);
   CHECK_CLOSE(model.get_v(), v, 1e-15);
}


TEST_CASE("force_output_flag")
{
   gm2calc::THDM_mass_eigenstates model;
   CHECK(!model.do_force_output());
   model.do_force_output(true);
   CHECK(model.do_force_output());
   model.do_force_output(false);
   CHECK(!model.do_force_output());
}


// A massless light fermion (u, d, e) must yield a finite a_mu, which
// is the limit m -> 0 of the result with a small mass.  In the general
// THDM the massless fermion still has a Yukawa coupling, if Pi_f != 0.
TEST_CASE("massless_light_fermions")
{
   const auto calc = [] (double m, bool general) {
      gm2calc::SM sm;
      sm.set_mu(0, m);
      sm.set_md(0, m);
      sm.set_ml(0, m);

      gm2calc::thdm::Mass_basis basis;
      basis.mh = 125;
      basis.mH = 400;
      basis.mA = 420;
      basis.mHp = 440;
      basis.sin_beta_minus_alpha = 0.995;
      basis.tan_beta = 3;
      basis.m122 = 40000;

      if (general) {
         basis.yukawa_type = gm2calc::thdm::Yukawa_type::general;
         basis.Pi_u(0,0) = 1e-3;
         basis.Pi_d(0,0) = 1e-3;
         basis.Pi_l(0,0) = 1e-3;
      }

      gm2calc::THDM model(basis, sm);

      return std::make_pair(gm2calc::calculate_amu_1loop(model),
                            gm2calc::calculate_amu_2loop(model));
   };

   for (const bool general: {false, true}) {
      INFO("general = " << general);

      const auto massless = calc(0, general);
      const auto light = calc(1e-9, general);

      CHECK(std::isfinite(massless.first));
      CHECK(std::isfinite(massless.second));
      CHECK_CLOSE(massless.first, light.first, 1e-14);
      CHECK_CLOSE(massless.second, light.second, 1e-8);
   }
}
