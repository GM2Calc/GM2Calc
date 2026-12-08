#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN 1

#include "doctest.h"

#include "gm2calc/gm2_1loop.h"
#include "gm2calc/gm2_2loop.h"
#include "gm2calc/gm2_error.h"
#include "gm2calc/gm2_error.hpp"
#include "gm2calc/gm2_uncertainty.h"
#include "gm2calc/THDM.h"
#include "gm2calc/SM.h"

#include "gm2calc/gm2_1loop.hpp"
#include "gm2calc/gm2_2loop.hpp"
#include "gm2calc/gm2_uncertainty.hpp"
#include "gm2_uncertainty_helpers.h"
#include "gm2_uncertainty_helpers.hpp"
#include "gm2calc/THDM.hpp"

#include <cstring>
#include <string>
#include <utility>


void setup_SM(gm2calc::SM& cppsm, gm2calc_SM& csm)
{
   cppsm.set_alpha_em_0(1.0/137);
   cppsm.set_alpha_em_mz(1.0/130);
   cppsm.set_alpha_s_mz(0.12);
   cppsm.set_mh(125);
   cppsm.set_mw(80);
   cppsm.set_mz(91);
   cppsm.set_mu(2, 173);
   cppsm.set_mu(1, 1.3);
   cppsm.set_md(2, 4.2);
   cppsm.set_ml(2, 1.8);
   cppsm.set_ckm_from_wolfenstein(0.8, 0.7, 0.6, 0.5);

   gm2calc_sm_set_to_default(&csm);

   csm.alpha_em_0 = cppsm.get_alpha_em_0();
   csm.alpha_em_mz = cppsm.get_alpha_em_mz();
   csm.alpha_s_mz = cppsm.get_alpha_s_mz();
   csm.mh = cppsm.get_mh();
   csm.mw = cppsm.get_mw();
   csm.mz = cppsm.get_mz();
   for (int i = 0; i < 3; i++) {
      csm.mu[i] = cppsm.get_mu(i);
      csm.md[i] = cppsm.get_md(i);
      csm.ml[i] = cppsm.get_ml(i);
   }
   for (int i = 0; i < 3; i++) {
      for (int k = 0; k < 3; k++) {
         csm.ckm_real[i][k] = std::real(cppsm.get_ckm(i, k));
         csm.ckm_imag[i][k] = std::imag(cppsm.get_ckm(i, k));
      }
   }
}


std::pair<gm2calc::THDM, gm2calc_THDM*> setup_mass_basis(gm2calc::thdm::Yukawa_type yukawa_type)
{
   gm2calc::thdm::Mass_basis basis;
   basis.yukawa_type = yukawa_type;
   basis.mh = 125;
   basis.mH = 400;
   basis.mA = 420;
   basis.mHp = 440;
   basis.sin_beta_minus_alpha = 0.999;
   basis.lambda_6 = 0;
   basis.lambda_7 = 0;
   basis.tan_beta = 3;
   basis.m122 = 40000;
   basis.zeta_u = 0.1;
   basis.zeta_d = 0.2;
   basis.zeta_l = 0.3;
   basis.Delta_u << 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9;
   basis.Delta_d = 2.0*basis.Delta_u;
   basis.Delta_l = 3.0*basis.Delta_u;
   basis.Pi_u << 4.0*basis.Delta_u;
   basis.Pi_d = 2.0*basis.Pi_u;
   basis.Pi_l = 3.0*basis.Pi_u;

   gm2calc_THDM_mass_basis cbasis;
   cbasis.yukawa_type = static_cast<gm2calc_THDM_yukawa_type>(yukawa_type);
   cbasis.mh = basis.mh;
   cbasis.mH = basis.mH;
   cbasis.mA = basis.mA;
   cbasis.mHp = basis.mHp;
   cbasis.sin_beta_minus_alpha = basis.sin_beta_minus_alpha;
   cbasis.lambda_6 = basis.lambda_6;
   cbasis.lambda_7 = basis.lambda_7;
   cbasis.tan_beta = basis.tan_beta;
   cbasis.m122 = basis.m122;
   cbasis.zeta_u = basis.zeta_u;
   cbasis.zeta_d = basis.zeta_d;
   cbasis.zeta_l = basis.zeta_l;
   for (int i = 0; i < 3; i++) {
      for (int k = 0; k < 3; k++) {
         cbasis.Delta_u[i][k] = basis.Delta_u(i, k);
         cbasis.Delta_d[i][k] = basis.Delta_d(i, k);
         cbasis.Delta_l[i][k] = basis.Delta_l(i, k);
         cbasis.Pi_u[i][k] = basis.Pi_u(i, k);
         cbasis.Pi_d[i][k] = basis.Pi_d(i, k);
         cbasis.Pi_l[i][k] = basis.Pi_l(i, k);
      }
   }

   gm2calc::SM cppsm;
   gm2calc_SM csm;
   setup_SM(cppsm, csm);

   gm2calc::thdm::Config cppconfig;
   gm2calc_THDM_config cconfig;
   gm2calc_thdm_config_set_to_default(&cconfig);

   gm2calc_THDM* mc = nullptr;
   const gm2calc_error error = gm2calc_thdm_new_with_mass_basis(&mc, &cbasis, &csm, &cconfig);

   REQUIRE_MESSAGE(error == gm2calc_NoError, gm2calc_error_str(error));
   REQUIRE(mc != nullptr);

   return std::make_pair(gm2calc::THDM(basis, cppsm, cppconfig), mc);
}


std::pair<gm2calc::THDM, gm2calc_THDM*> setup_gauge_basis(gm2calc::thdm::Yukawa_type yukawa_type)
{
   gm2calc::thdm::Gauge_basis basis;
   basis.yukawa_type = yukawa_type;
   basis.lambda << 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1;
   basis.tan_beta = 3;
   basis.m122 = 40000;
   basis.zeta_u = 0.1;
   basis.zeta_d = 0.2;
   basis.zeta_l = 0.3;
   basis.Delta_u << 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9;
   basis.Delta_d = 2.0*basis.Delta_u;
   basis.Delta_l = 3.0*basis.Delta_u;
   basis.Pi_u << 4.0*basis.Delta_u;
   basis.Pi_d = 2.0*basis.Pi_u;
   basis.Pi_l = 3.0*basis.Pi_u;

   gm2calc_THDM_gauge_basis cbasis;
   cbasis.yukawa_type = static_cast<gm2calc_THDM_yukawa_type>(yukawa_type);
   for (int i = 0; i < 7; i++) {
      cbasis.lambda[i] = basis.lambda(i);
   }
   cbasis.tan_beta = basis.tan_beta;
   cbasis.m122 = basis.m122;
   cbasis.zeta_u = basis.zeta_u;
   cbasis.zeta_d = basis.zeta_d;
   cbasis.zeta_l = basis.zeta_l;
   for (int i = 0; i < 3; i++) {
      for (int k = 0; k < 3; k++) {
         cbasis.Delta_u[i][k] = basis.Delta_u(i, k);
         cbasis.Delta_d[i][k] = basis.Delta_d(i, k);
         cbasis.Delta_l[i][k] = basis.Delta_l(i, k);
         cbasis.Pi_u[i][k] = basis.Pi_u(i, k);
         cbasis.Pi_d[i][k] = basis.Pi_d(i, k);
         cbasis.Pi_l[i][k] = basis.Pi_l(i, k);
      }
   }

   gm2calc::SM cppsm;
   gm2calc_SM csm;
   setup_SM(cppsm, csm);

   gm2calc::thdm::Config cppconfig;
   gm2calc_THDM_config cconfig;
   gm2calc_thdm_config_set_to_default(&cconfig);

   gm2calc_THDM* mc = nullptr;
   const gm2calc_error error = gm2calc_thdm_new_with_gauge_basis(&mc, &cbasis, &csm, &cconfig);

   REQUIRE_MESSAGE(error == gm2calc_NoError, gm2calc_error_str(error));
   REQUIRE(mc != nullptr);

   return std::make_pair(gm2calc::THDM(basis, cppsm, cppconfig), mc);
}


void test_mass_basis(gm2calc::thdm::Yukawa_type yukawa_type)
{
   const auto models = setup_mass_basis(yukawa_type);
   const auto mcpp = models.first;
   const auto mc   = models.second;

   CHECK(gm2calc_thdm_calculate_amu_1loop(mc) == gm2calc::calculate_amu_1loop(mcpp));
   CHECK(gm2calc_thdm_calculate_amu_2loop(mc) == gm2calc::calculate_amu_2loop(mcpp));
   CHECK(gm2calc_thdm_calculate_amu_2loop_fermionic(mc) == gm2calc::calculate_amu_2loop_fermionic(mcpp));
   CHECK(gm2calc_thdm_calculate_amu_2loop_bosonic(mc) == gm2calc::calculate_amu_2loop_bosonic(mcpp));
   CHECK(gm2calc_thdm_calculate_uncertainty_amu_0loop(mc) == gm2calc::calculate_uncertainty_amu_0loop(mcpp));
   CHECK(gm2calc_thdm_calculate_uncertainty_amu_1loop(mc) == gm2calc::calculate_uncertainty_amu_1loop(mcpp));
   CHECK(gm2calc_thdm_calculate_uncertainty_amu_2loop(mc) == gm2calc::calculate_uncertainty_amu_2loop(mcpp));

   gm2calc_thdm_free(mc);
}


void test_gauge_basis(gm2calc::thdm::Yukawa_type yukawa_type)
{
   const auto models = setup_gauge_basis(yukawa_type);
   const auto mcpp = models.first;
   const auto mc   = models.second;

   CHECK(gm2calc_thdm_calculate_amu_1loop(mc) == gm2calc::calculate_amu_1loop(mcpp));
   CHECK(gm2calc_thdm_calculate_amu_2loop(mc) == gm2calc::calculate_amu_2loop(mcpp));
   CHECK(gm2calc_thdm_calculate_amu_2loop_fermionic(mc) == gm2calc::calculate_amu_2loop_fermionic(mcpp));
   CHECK(gm2calc_thdm_calculate_amu_2loop_bosonic(mc) == gm2calc::calculate_amu_2loop_bosonic(mcpp));
   CHECK(gm2calc_thdm_calculate_uncertainty_amu_0loop(mc) == gm2calc::calculate_uncertainty_amu_0loop(mcpp));
   CHECK(gm2calc_thdm_calculate_uncertainty_amu_1loop(mc) == gm2calc::calculate_uncertainty_amu_1loop(mcpp));
   CHECK(gm2calc_thdm_calculate_uncertainty_amu_2loop(mc) == gm2calc::calculate_uncertainty_amu_2loop(mcpp));

   gm2calc_thdm_free(mc);
}


TEST_CASE("mass_basis")
{
   test_mass_basis(gm2calc::thdm::Yukawa_type::type_1);
   test_mass_basis(gm2calc::thdm::Yukawa_type::type_2);
   test_mass_basis(gm2calc::thdm::Yukawa_type::type_X);
   test_mass_basis(gm2calc::thdm::Yukawa_type::type_Y);
   test_mass_basis(gm2calc::thdm::Yukawa_type::aligned);
   test_mass_basis(gm2calc::thdm::Yukawa_type::general);
}


TEST_CASE("gauge_basis")
{
   test_gauge_basis(gm2calc::thdm::Yukawa_type::type_1);
   test_gauge_basis(gm2calc::thdm::Yukawa_type::type_2);
   test_gauge_basis(gm2calc::thdm::Yukawa_type::type_X);
   test_gauge_basis(gm2calc::thdm::Yukawa_type::type_Y);
   test_gauge_basis(gm2calc::thdm::Yukawa_type::aligned);
   test_gauge_basis(gm2calc::thdm::Yukawa_type::general);
}


TEST_CASE("uncertainty_with_given_amu")
{
   const auto models = setup_mass_basis(gm2calc::thdm::Yukawa_type::type_2);
   const auto mcpp = models.first;
   const auto mc   = models.second;

   const double amu1L = gm2calc::calculate_amu_1loop(mcpp);
   const double amu2L = gm2calc::calculate_amu_2loop(mcpp);

   CHECK(gm2calc_thdm_calculate_uncertainty_amu_0loop_amu1L_amu2L(mc, amu1L, amu2L)
         == gm2calc::calculate_uncertainty_amu_0loop(mcpp, amu1L, amu2L));
   CHECK(gm2calc_thdm_calculate_uncertainty_amu_1loop_amu1L_amu2L(mc, amu1L, amu2L)
         == gm2calc::calculate_uncertainty_amu_1loop(mcpp, amu1L, amu2L));
   CHECK(gm2calc_thdm_calculate_uncertainty_amu_2loop_amu1L_amu2L(mc, amu1L, amu2L)
         == gm2calc::calculate_uncertainty_amu_2loop(mcpp, amu1L, amu2L));
   CHECK(gm2calc_thdm_calculate_uncertainty_amu_0loop_amu1L_amu2L(mc, amu1L, amu2L)
         == gm2calc_thdm_calculate_uncertainty_amu_0loop(mc));
   CHECK(gm2calc_thdm_calculate_uncertainty_amu_1loop_amu1L_amu2L(mc, amu1L, amu2L)
         == gm2calc_thdm_calculate_uncertainty_amu_1loop(mc));
   CHECK(gm2calc_thdm_calculate_uncertainty_amu_2loop_amu1L_amu2L(mc, amu1L, amu2L)
         == gm2calc_thdm_calculate_uncertainty_amu_2loop(mc));

   gm2calc_thdm_free(mc);
}


TEST_CASE("int_to_c_yukawa_type")
{
   CHECK(int_to_c_yukawa_type(1) == gm2calc_THDM_type_1);
   CHECK(int_to_c_yukawa_type(2) == gm2calc_THDM_type_2);
   CHECK(int_to_c_yukawa_type(3) == gm2calc_THDM_type_X);
   CHECK(int_to_c_yukawa_type(4) == gm2calc_THDM_type_Y);
   CHECK(int_to_c_yukawa_type(5) == gm2calc_THDM_aligned);
   CHECK(int_to_c_yukawa_type(6) == gm2calc_THDM_general);
   // invalid values: error message and fall back to the general THDM
   CHECK(int_to_c_yukawa_type(0) == gm2calc_THDM_general);
   CHECK(int_to_c_yukawa_type(7) == gm2calc_THDM_general);
}


TEST_CASE("error_codes")
{
   gm2calc_SM csm;
   gm2calc_sm_set_to_default(&csm);

   gm2calc_THDM_config cconfig;
   gm2calc_thdm_config_set_to_default(&cconfig);

   gm2calc_THDM_mass_basis mbasis;
   std::memset(&mbasis, 0, sizeof(mbasis));
   mbasis.yukawa_type = gm2calc_THDM_type_2;
   mbasis.mh = 125;
   mbasis.mH = 400;
   mbasis.mA = 420;
   mbasis.mHp = 440;
   mbasis.sin_beta_minus_alpha = 0.999;
   mbasis.tan_beta = 3;
   mbasis.m122 = 40000;

   gm2calc_THDM_gauge_basis gbasis;
   std::memset(&gbasis, 0, sizeof(gbasis));
   gbasis.yukawa_type = gm2calc_THDM_type_2;
   gbasis.lambda[0] = 0.26;
   gbasis.lambda[1] = 0.26;
   gbasis.lambda[2] = 0.5;
   gbasis.tan_beta = 3;
   gbasis.m122 = 40000;

   gm2calc_thdm_config_set_to_default(nullptr);

   // null model pointer
   CHECK(gm2calc_thdm_new_with_mass_basis(nullptr, &mbasis, &csm, &cconfig) == gm2calc_InvalidInput);
   CHECK(gm2calc_thdm_new_with_gauge_basis(nullptr, &gbasis, &csm, &cconfig) == gm2calc_InvalidInput);

   gm2calc_THDM* mc = nullptr;

   // valid input
   CHECK(gm2calc_thdm_new_with_mass_basis(&mc, &mbasis, &csm, &cconfig) == gm2calc_NoError);
   CHECK(mc != nullptr);
   gm2calc_thdm_free(mc);
   CHECK(gm2calc_thdm_new_with_gauge_basis(&mc, &gbasis, &csm, &cconfig) == gm2calc_NoError);
   CHECK(mc != nullptr);
   gm2calc_thdm_free(mc);

   // invalid input
   mbasis.tan_beta = -1;
   CHECK(gm2calc_thdm_new_with_mass_basis(&mc, &mbasis, &csm, &cconfig) == gm2calc_InvalidInput);
   CHECK(mc == nullptr);
   mbasis.tan_beta = 3;

   gbasis.tan_beta = -1;
   CHECK(gm2calc_thdm_new_with_gauge_basis(&mc, &gbasis, &csm, &cconfig) == gm2calc_InvalidInput);
   CHECK(mc == nullptr);
   gbasis.tan_beta = 3;

   // tachyons
   gbasis.m122 = -40000;
   CHECK(gm2calc_thdm_new_with_gauge_basis(&mc, &gbasis, &csm, &cconfig) == gm2calc_PhysicalProblem);
   CHECK(mc == nullptr);
}


TEST_CASE("error_str")
{
   CHECK(std::strcmp(gm2calc_error_str(gm2calc_NoError), "no error") == 0);
   CHECK(std::strcmp(gm2calc_error_str(gm2calc_InvalidInput), "Input parameter set to invalid value") == 0);
   CHECK(std::strcmp(gm2calc_error_str(gm2calc_PhysicalProblem), "Physical problem has occurred during calculation") == 0);
   CHECK(std::strcmp(gm2calc_error_str(gm2calc_UnknownError), "Unknown error") == 0);
}


/// returns the message of the exception thrown by the given function
template <class F>
std::string get_exception_message(F&& f)
{
   try {
      f();
   } catch (const gm2calc::Error& e) {
      return e.what();
   }
   FAIL("no exception thrown");
   return {};
}


TEST_CASE("error_message")
{
   // C++ and C input parameters (C++ defaults are equal to C defaults)
   gm2calc::SM sm;
   gm2calc_SM csm;
   gm2calc_sm_set_to_default(&csm);

   gm2calc::thdm::Config config;
   gm2calc_THDM_config cconfig;
   gm2calc_thdm_config_set_to_default(&cconfig);

   gm2calc::thdm::Mass_basis mbasis;
   mbasis.yukawa_type = gm2calc::thdm::Yukawa_type::type_2;
   mbasis.mh = 125;
   mbasis.mH = 400;
   mbasis.mA = 420;
   mbasis.mHp = 440;
   mbasis.sin_beta_minus_alpha = 0.999;
   mbasis.tan_beta = 3;
   mbasis.m122 = 40000;

   gm2calc_THDM_mass_basis cmbasis;
   std::memset(&cmbasis, 0, sizeof(cmbasis));
   cmbasis.yukawa_type = gm2calc_THDM_type_2;
   cmbasis.mh = mbasis.mh;
   cmbasis.mH = mbasis.mH;
   cmbasis.mA = mbasis.mA;
   cmbasis.mHp = mbasis.mHp;
   cmbasis.sin_beta_minus_alpha = mbasis.sin_beta_minus_alpha;
   cmbasis.tan_beta = mbasis.tan_beta;
   cmbasis.m122 = mbasis.m122;

   gm2calc::thdm::Gauge_basis gbasis;
   gbasis.yukawa_type = gm2calc::thdm::Yukawa_type::type_2;
   gbasis.lambda << 0.26, 0.26, 0.5, 0, 0, 0, 0;
   gbasis.tan_beta = 3;
   gbasis.m122 = 40000;

   gm2calc_THDM_gauge_basis cgbasis;
   std::memset(&cgbasis, 0, sizeof(cgbasis));
   cgbasis.yukawa_type = gm2calc_THDM_type_2;
   for (int i = 0; i < 7; i++) {
      cgbasis.lambda[i] = gbasis.lambda(i);
   }
   cgbasis.tan_beta = gbasis.tan_beta;
   cgbasis.m122 = gbasis.m122;

   gm2calc_THDM* mc = nullptr;

   // null model pointer
   CHECK(gm2calc_thdm_new_with_mass_basis(nullptr, &cmbasis, &csm, &cconfig) == gm2calc_InvalidInput);
   CHECK(!std::string(gm2calc_error_message()).empty());

   // valid input: message is cleared
   CHECK(gm2calc_thdm_new_with_mass_basis(&mc, &cmbasis, &csm, &cconfig) == gm2calc_NoError);
   CHECK(std::string(gm2calc_error_message()).empty());
   gm2calc_thdm_free(mc);

   // invalid input parameters: C message == C++ exception message
   mbasis.tan_beta = cmbasis.tan_beta = -1;
   CHECK(gm2calc_thdm_new_with_mass_basis(&mc, &cmbasis, &csm, &cconfig) == gm2calc_InvalidInput);
   CHECK(std::string(gm2calc_error_message()) ==
         get_exception_message([&] { gm2calc::THDM(mbasis, sm, config); }));
   mbasis.tan_beta = cmbasis.tan_beta = 3;

   // invalid SM input parameters
   sm.set_mz(0);
   csm.mz = 0;
   CHECK(gm2calc_thdm_new_with_gauge_basis(&mc, &cgbasis, &csm, &cconfig) == gm2calc_InvalidInput);
   CHECK(std::string(gm2calc_error_message()) ==
         get_exception_message([&] { gm2calc::THDM(gbasis, sm, config); }));
   sm = gm2calc::SM();
   gm2calc_sm_set_to_default(&csm);

   // tachyons
   gbasis.m122 = cgbasis.m122 = -40000;
   CHECK(gm2calc_thdm_new_with_gauge_basis(&mc, &cgbasis, &csm, &cconfig) == gm2calc_PhysicalProblem);
   CHECK(std::string(gm2calc_error_message()) ==
         get_exception_message([&] { gm2calc::THDM(gbasis, sm, config); }));
   gbasis.m122 = cgbasis.m122 = 40000;

   // valid input: message is cleared again
   CHECK(gm2calc_thdm_new_with_gauge_basis(&mc, &cgbasis, &csm, &cconfig) == gm2calc_NoError);
   CHECK(std::string(gm2calc_error_message()).empty());
   gm2calc_thdm_free(mc);
}
