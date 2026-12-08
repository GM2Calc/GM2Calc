#define DOCTEST_CONFIG_IMPLEMENT_WITH_MAIN 1

#include "doctest.h"
#include "check_close.hpp"
#include "gm2_ffunctions.hpp"
#include "read_data.hpp"
#include <cmath>
#include <initializer_list>
#include <limits>
#include <string>


TEST_CASE("limits -> 0")
{
   const double PI = 3.141592653589793;
   const double eps = std::numeric_limits<double>::epsilon();

   CHECK_CLOSE(gm2calc::F1C(0.0), 4.0, eps);
   CHECK_CLOSE(gm2calc::F1N(0.0), 2.0, eps);
   CHECK_CLOSE(gm2calc::F2N(0.0), 3.0, eps);
   CHECK_CLOSE(gm2calc::F3N(0.0), 8.0/105.0, eps);
   CHECK_CLOSE(gm2calc::F4N(0.0), -3.0*(-9.0 + PI*PI)/4.0, eps);

   CHECK(gm2calc::Iabc(0.0, 0.0, 0.0) == 0.0);
   CHECK(gm2calc::Iabc(0.0, 0.0, 1.0) == 0.0);
   CHECK_CLOSE(gm2calc::Iabc(0.0, 1.0, 1.0), 1.0, eps);
   CHECK_CLOSE(gm2calc::Iabc(0.0, 1.0, 2.0), std::log(4.0)/3, eps);
}

TEST_CASE("limits -> 1")
{
   const double eps = std::numeric_limits<double>::epsilon();

   CHECK_CLOSE(gm2calc::F1C(1.0), 1.0, eps);
   CHECK_CLOSE(gm2calc::F2C(1.0), 1.0, eps);
   CHECK_CLOSE(gm2calc::F3C(1.0), 1.0, eps);
   CHECK_CLOSE(gm2calc::F4C(1.0), 1.0, eps);

   CHECK_CLOSE(gm2calc::F1N(1.0), 1.0, eps);
   CHECK_CLOSE(gm2calc::F2N(1.0), 1.0, eps);
   CHECK_CLOSE(gm2calc::F3N(1.0), 1.0, eps);
   CHECK_CLOSE(gm2calc::F4N(1.0), 1.0, eps);

   CHECK_CLOSE(gm2calc::Fa(1.0, 1.0), 0.25, eps);
   CHECK_CLOSE(gm2calc::Fb(1.0, 1.0), 1.0/12.0, eps);

   CHECK_CLOSE(gm2calc::G3(1.0), 1.0/3.0, eps);
   CHECK_CLOSE(gm2calc::G4(1.0), 1.0/6.0, eps);

   CHECK_CLOSE(gm2calc::Iabc(1.0, 1.0, 1.0), 0.5, eps);
}

TEST_CASE("symmetries")
{
   const double eps = std::numeric_limits<double>::epsilon();

   using gm2calc::Iabc;

   CHECK_CLOSE(gm2calc::Fa(2.0, 1.0), gm2calc::Fa(1.0, 2.0), eps);
   CHECK_CLOSE(gm2calc::Fa(2.0, 3.0), gm2calc::Fa(3.0, 2.0), eps);
   CHECK_CLOSE(gm2calc::Fb(2.0, 1.0), gm2calc::Fb(1.0, 2.0), eps);
   CHECK_CLOSE(gm2calc::Fb(2.0, 3.0), gm2calc::Fb(3.0, 2.0), eps);

   CHECK_CLOSE(Iabc(1.0, 1.0, 2.0), Iabc(1.0, 2.0, 1.0), eps);
   CHECK_CLOSE(Iabc(1.0, 1.0, 2.0), Iabc(2.0, 1.0, 1.0), eps);
   CHECK_CLOSE(Iabc(1.0, 2.0, 2.0), Iabc(2.0, 2.0, 1.0), eps);
   CHECK_CLOSE(Iabc(1.0, 2.0, 2.0), Iabc(2.0, 1.0, 2.0), eps);
   CHECK_CLOSE(Iabc(1.0, 2.0, 3.0), Iabc(2.0, 3.0, 1.0), eps);
   CHECK_CLOSE(Iabc(1.0, 2.0, 3.0), Iabc(3.0, 2.0, 1.0), eps);
   CHECK_CLOSE(Iabc(1.0, 2.0, 3.0), Iabc(2.0, 1.0, 3.0), eps);
   CHECK_CLOSE(Iabc(1.0, 2.0, 3.0), Iabc(1.0, 3.0, 2.0), eps);
   CHECK_CLOSE(Iabc(1.0, 2.0, 3.0), Iabc(3.0, 2.0, 1.0), eps);
}

TEST_CASE("errors")
{
   CHECK(std::isnan(gm2calc::F1(-1)));
   CHECK(std::isnan(gm2calc::F2(-1)));
   CHECK(std::isnan(gm2calc::F3(-1)));

   CHECK(std::isnan(gm2calc::Fa(-1, 0)));
   CHECK(std::isnan(gm2calc::Fa(0, -1)));
   CHECK(std::isnan(gm2calc::Fa(-1, -1)));

   CHECK(std::isnan(gm2calc::Fb(-1, 0)));
   CHECK(std::isnan(gm2calc::Fb(0, -1)));
   CHECK(std::isnan(gm2calc::Fb(-1, -1)));

   CHECK(std::isnan(gm2calc::FPZ(-1, 0)));
   CHECK(std::isnan(gm2calc::FPZ(0, -1)));
   CHECK(std::isnan(gm2calc::FPZ(-1, -1)));

   CHECK(std::isnan(gm2calc::FSZ(-1, 0)));
   CHECK(std::isnan(gm2calc::FSZ(0, -1)));
   CHECK(std::isnan(gm2calc::FSZ(-1, -1)));

   CHECK(std::isnan(gm2calc::f_PS(-1)));
   CHECK(std::isnan(gm2calc::f_S(-1)));
   CHECK(std::isnan(gm2calc::f_sferm(-1)));
   CHECK(std::isnan(gm2calc::f_CSl(-1)));
   CHECK(std::isnan(gm2calc::f_CSd(-1, 0, 1, 1)));
   CHECK(std::isnan(gm2calc::f_CSd(0, -1, 1, 1)));
   CHECK(std::isnan(gm2calc::f_CSd(-1, -1, 1, 1)));
   CHECK(std::isnan(gm2calc::f_CSu(-1, 0, 1, 1)));
   CHECK(std::isnan(gm2calc::f_CSu(0, -1, 1, 1)));
   CHECK(std::isnan(gm2calc::f_CSu(-1, -1, 1, 1)));

   CHECK(std::isnan(gm2calc::FCWl(-1, 0)));
   CHECK(std::isnan(gm2calc::FCWl(0, -1)));
   CHECK(std::isnan(gm2calc::FCWl(-1, -1)));

   CHECK(std::isnan(gm2calc::FCWu(-1, 0, 0, 0, 1, 1)));
   CHECK(std::isnan(gm2calc::FCWu(0, -1, 0, 0, 1, 1)));
   CHECK(std::isnan(gm2calc::FCWu(0, 0, -1, 0, 1, 1)));
   CHECK(std::isnan(gm2calc::FCWu(0, 0, 0, -1, 1, 1)));

   CHECK(std::isnan(gm2calc::FCWd(-1, 0, 0, 0, 1, 1)));
   CHECK(std::isnan(gm2calc::FCWd(0, -1, 0, 0, 1, 1)));
   CHECK(std::isnan(gm2calc::FCWd(0, 0, -1, 0, 1, 1)));
   CHECK(std::isnan(gm2calc::FCWd(0, 0, 0, -1, 1, 1)));
}

TEST_CASE("test_zero_arguments")
{
   CHECK(gm2calc::Fa(0, 0) == 0);
   CHECK(gm2calc::Fb(0, 0) == 0);

   CHECK(gm2calc::FPZ(0, 1) == 0);
   CHECK(gm2calc::FPZ(1, 0) == 0);
   CHECK(gm2calc::FSZ(0, 1) == 0);
   CHECK(gm2calc::FSZ(1, 0) == 0);
   CHECK(gm2calc::FCWl(0, 1) == 0);
   CHECK(gm2calc::FCWl(1, 0) == 0);
}

/// compares func with data from file; for |f| close to zero, where a
/// relative comparison is not meaningful, an absolute deviation up to
/// eps_abs is accepted
template <typename T>
void test_1(const char* func_name, T func, double eps, double eps_abs = 0)
{
   const std::string filename(std::string(TEST_DATA_DIR) + PATH_SEPARATOR + func_name + ".txt");
   const auto data = gm2calc::test::read_from_file<double>(filename);

   for (const auto& v: data) {
      if (v.size() < 2) {
         continue;
      }

      const auto x          = v.at(0);
      const auto f_expected = v.at(1);
      const auto f_gm2calc  = func(x);

      INFO("x = " << x << ", " << std::string(func_name) << "(expected) = " << f_expected
                  << ", " << func_name << "(gm2calc) = " << f_gm2calc);

      CHECK_CLOSE_REL_ABS(f_expected, f_gm2calc, eps, eps_abs);
   }
}

TEST_CASE("test_F")
{
   test_1("F1C", [] (double x) { return gm2calc::F1C(x); }, 1e-12);
   test_1("F2C", [] (double x) { return gm2calc::F2C(x); }, 1e-12);
   // F3C has a zero close to x = 0.52
   test_1("F3C", [] (double x) { return gm2calc::F3C(x); }, 1e-12, 1e-12);
   test_1("F4C", [] (double x) { return gm2calc::F4C(x); }, 1e-12);

   test_1("F1N", [] (double x) { return gm2calc::F1N(x); }, 1e-12);
   test_1("F2N", [] (double x) { return gm2calc::F2N(x); }, 1e-12);
   test_1("F3N", [] (double x) { return gm2calc::F3N(x); }, 1e-12);
   test_1("F4N", [] (double x) { return gm2calc::F4N(x); }, 1e-12);

   test_1("F1" , [] (double x) { return gm2calc::F1(x);  }, 1e-14);
   test_1("F1t", [] (double x) { return gm2calc::F1t(x); }, 1e-14);
   test_1("F2" , [] (double x) { return gm2calc::F2(x);  }, 1e-14);
   test_1("F3" , [] (double x) { return gm2calc::F3(x);  }, 1e-14);

   test_1("fPS", [] (double x) { return gm2calc::f_PS(x);}, 1e-14);
   test_1("fS" , [] (double x) { return gm2calc::f_S(x); }, 1e-13);
   test_1("fsferm", [] (double x) { return gm2calc::f_sferm(x); }, 1e-14);
   test_1("fCl" , [] (double x) { return gm2calc::f_CSl(x); }, 1e-14);
}

TEST_CASE("test_G")
{
   test_1("G3", [] (double x) { return gm2calc::G3(x); }, 1e-14);
   test_1("G4", [] (double x) { return gm2calc::G4(x); }, 1e-14);
}

/// compares func with data from file; for |f| close to zero, where a
/// relative comparison is not meaningful, an absolute deviation up to
/// eps_abs is accepted
template <typename T>
void test_2(const char* func_name, T func, double eps, double eps_abs = 0)
{
   const std::string filename(std::string(TEST_DATA_DIR) + PATH_SEPARATOR + func_name + ".txt");
   const auto data = gm2calc::test::read_from_file<double>(filename);

   for (const auto& v: data) {
      if (v.size() < 3) {
         continue;
      }

      const auto x          = v.at(0);
      const auto y          = v.at(1);
      const auto f_expected = v.at(2);
      const auto f_gm2calc  = func(x, y);

      INFO("x = " << x << ", y = " << y << ", " << std::string(func_name)
                  << "(expected) = " << f_expected << ", " << func_name
                  << "(gm2calc) = " << f_gm2calc);

      CHECK_CLOSE_REL_ABS(f_expected, f_gm2calc, eps, eps_abs);
   }
}

TEST_CASE("test_Fxy")
{
   test_2("Fa", [] (double x, double y) { return gm2calc::Fa(x,y); }, 1e-13);
   test_2("Fb", [] (double x, double y) { return gm2calc::Fb(x,y); }, 1e-13);
   // lambda_2 vanishes at the threshold sqrt(x) + sqrt(y) = 1, where the
   // rounding of the decimal input values in the data file to double
   // precision changes lambda_2 by up to O(1e-16)
   test_2("Lambda2", [] (double x, double y) { return gm2calc::lambda_2(x,y,1); }, 1e-14, 1e-15);
   test_2("FPZ", [] (double x, double y) { return gm2calc::FPZ(x,y); }, 1e-13);
   test_2("FSZ", [] (double x, double y) { return gm2calc::FSZ(x,y); }, 1e-12);
   test_2("FCWl", [] (double x, double y) { return gm2calc::FCWl(x,y); }, 1e-11);
   test_2("fCSd", [] (double x, double y) { return gm2calc::f_CSd(x, y, 1, 1); }, 1e-10);
   test_2("fCSu", [] (double x, double y) { return gm2calc::f_CSu(x, y, 1, 1); }, 1e-10);
   test_2("FCWd", [] (double x, double y) { return gm2calc::FCWd(x, 2*x, y, 2*y, 1, 1); }, 1e-9);
   test_2("FCWu", [] (double x, double y) { return gm2calc::FCWu(x, 2*x, y, 2*y, 1, 1); }, 1e-10);
}

// f_PS(z) and f_S(z) close to z = 1/4, where the closed formulas are
// numerically unstable, and at the boundaries of the window, where the
// Pade approximant is used.  Reference values calculated with mpmath
// with 60 digits.
TEST_CASE("test_f_PS_f_S_close_to_quarter")
{
   struct Data { double z, fPS, fS; };

   const Data data[] = {
      {0.24999999999999975   , 1.3862943611198901    , -0.9999999999999996   },
      {0.2500000000000003    , 1.3862943611198912    , -1.0000000000000004   },
      {0.249999999           , 1.386294358756439     , -0.9999999983634517   },
      {0.250000001           , 1.3862943634833422    , -1.0000000016365485   },
      {0.24999               , 1.3862707262545104    , -0.9999836342690627   },
      {0.25001               , 1.3863179952871185    , -1.0000163652364804   },
      {0.2                   , 1.2583177569431554    , -0.911215489192253    },
      {0.3                   , 1.4965739204029762    , -1.076245885565629    },
      {0.19999999999999982   , 1.2583177569431547    , -0.9112154891922527   },
      {0.3000000000000003    , 1.4965739204029769    , -1.0762458855656294   },
   };

   const double eps = 2e-15;

   for (const auto& d: data) {
      INFO("z = " << d.z);
      CHECK_CLOSE(gm2calc::f_PS(d.z), d.fPS, eps);
      CHECK_CLOSE(gm2calc::f_S(d.z), d.fS, eps);
   }
}

// Iabc(a,b,c) close to a = b = c, where the closed formula is
// numerically unstable, and at the boundary (c^2 - a^2)/c^2 = 0.1 of
// the window, where the Taylor series is used.  Reference values
// calculated with mpmath with 80 digits.
TEST_CASE("test_Iabc_close_to_triple_degeneracy")
{
   struct Data { double a, b, c, I; };

   const Data data[] = {
      {499.99999975, 500.000000125, 500.0, 2.0000000003333336e-06},
      {500.0000249999994, 499.99999249999996, 500.0, 1.999999953333336e-06},
      {499.99974999993753, 500.0002499999375, 500.0, 2.0000000000003332e-06},
      {500.00249999375, 500.0012499984375, 500.0, 1.999990000058333e-06},
      {499.9749993749688, 499.9924999437492, 500.0, 2.000086671300283e-06},
      {500.0249993750312, 500.0224994937727, 500.0, 1.999873342365979e-06},
      {499.7499374687305, 500.1249843789051, 500.0, 2.000333583458425e-06},
      {502.4937810560445, 497.49371855331, 500.0, 2.000033334666738e-06},
      {474.34167537756997, 491.59604860088126, 500.0, 2.094021360964431e-06},
      {474.3416226729423, 491.59603164929365, 500.0, 2.094021559954267e-06},
   };

   const double eps = 5e-15;

   for (const auto& d: data) {
      INFO("a = " << d.a << ", b = " << d.b << ", c = " << d.c);
      CHECK_CLOSE(gm2calc::Iabc(d.a, d.b, d.c), d.I, eps);
      CHECK_CLOSE(gm2calc::Iabc(d.c, d.a, d.b), d.I, eps);
      CHECK_CLOSE(gm2calc::Iabc(d.b, d.c, d.a), d.I, eps);
   }
}

// FPZ(x,y), FSZ(x,y) and FCWl(x,y) close to the diagonal x = y,
// close to the removable singularity of FPZ(x,x) and FSZ(x,x) at
// x = 1/4 and for large arguments.  Reference values calculated with
// mpmath with 60 digits.
TEST_CASE("test_FPZ_FSZ_FCWl_near_diagonal")
{
   struct Data { double x, y, FPZ, FSZ, FCWl; };

   const Data data[] = {
      {1.0                   , 0.99999999            , -1.5626048224596392   , 1.1252096492932302    , -0.1449340664495451   },
      {1.0                   , 0.9999999             , -1.5626047924596373   , 1.1252096286587945    , -0.14493406286141286  },
      {0.3                   , 0.30000029999999994   , -0.877803581878481    , 0.6490658562554812    , -0.06938799799643013  },
      {0.2500001             , 0.2500001             , -0.795431628244674    , 0.5908630310274402    , -0.061277140582491604 },
      {0.2500025             , 0.2499975             , -0.7954314536730818   , 0.5908629073893678    , -0.06127712364888023  },
      {20.0                  , 20.0000002            , -4.066178307308472    , 2.817841164268433     , -0.4983912572598357   },
      {2000.0                , 2000.0019999999997    , -8.602364441302857    , 5.845929967390952     , -1.239680024387332    },
   };

   const double eps = 1e-11;

   for (const auto& d: data) {
      INFO("x = " << d.x << ", y = " << d.y);
      CHECK_CLOSE(gm2calc::FPZ(d.x, d.y), d.FPZ, eps);
      CHECK_CLOSE(gm2calc::FSZ(d.x, d.y), d.FSZ, eps);
      CHECK_CLOSE(gm2calc::FCWl(d.x, d.y), d.FCWl, eps);
      // symmetry
      CHECK_CLOSE(gm2calc::FPZ(d.y, d.x), d.FPZ, eps);
      CHECK_CLOSE(gm2calc::FSZ(d.y, d.x), d.FSZ, eps);
      CHECK_CLOSE(gm2calc::FCWl(d.y, d.x), d.FCWl, eps);
   }
}

/// compares func with data from file; for |f| close to zero, where a
/// relative comparison is not meaningful, an absolute deviation up to
/// eps_abs is accepted
template <typename T>
void test_3(const char* func_name, T func, double eps, double eps_abs = 0)
{
   const std::string filename(std::string(TEST_DATA_DIR) + PATH_SEPARATOR + func_name + ".txt");
   const auto data = gm2calc::test::read_from_file<double>(filename);

   for (const auto& v: data) {
      if (v.size() < 4) {
         continue;
      }

      const auto x          = v.at(0);
      const auto y          = v.at(1);
      const auto z          = v.at(2);
      const auto f_expected = v.at(3);
      const auto f_gm2calc  = func(x, y, z);

      INFO("x = " << x << ", y = " << y << ", z = " << z << ", " << std::string(func_name)
                  << "(expected) = " << f_expected << ", " << func_name
                  << "(gm2calc) = " << f_gm2calc);

      CHECK_CLOSE_REL_ABS(f_expected, f_gm2calc, eps, eps_abs);
   }
}

TEST_CASE("test_Iabc")
{
   test_3("Iabc", [] (double x, double y, double z) { return gm2calc::Iabc(x,y,z); }, 1e-12);
   // Phi vanishes at the threshold sqrt(y) + sqrt(z) = sqrt(x), see Lambda2
   test_3("Phi" , [] (double x, double y, double z) { return gm2calc::Phi(x,y,z);  }, 1e-13, 1e-14);
}

// test relation between Phi(x,y,z) and f_PS(x)
TEST_CASE("test_Phi_f_PS")
{
   const int N = 100;
   const double eps = 1e-12;
   const double xstart = 0.1, xstop = 10;
   const double ystart = 0.1, ystop = 10;

   for (int ix = 0; ix <= N; ix++) {
      for (int iy = 0; iy <= N; iy++) {
         const double x = xstart + ix*(xstop - xstart)/N;
         const double y = ystart + iy*(ystop - ystart)/N;

         const double phi = gm2calc::Phi(x, y, y)/(x - 4*y);
         const double fPS  = 0.5*x/y*gm2calc::f_PS(y/x);

         INFO("x = " << x << ", y = " << y
              << ", Phi(x,y,y) = " << phi << ", f_PS(y/x) = " << fPS);

         CHECK_CLOSE(phi, fPS, eps);
      }
   }
}

// test relation between Phi(x,y,z) and f_S(x)
TEST_CASE("test_Phi_f_S")
{
   const int N = 100;
   const double eps = 1e-12;
   const double xstart = 0.1, xstop = 10;
   const double ystart = 0.1, ystop = 10;

   for (int ix = 0; ix <= N; ix++) {
      for (int iy = 0; iy <= N; iy++) {
         const double x = xstart + ix*(xstop - xstart)/N;
         const double y = ystart + iy*(ystop - ystart)/N;

         const double phi = -2 + std::log(x/y) - (x - 2*y)/x*gm2calc::Phi(x, y, y)/(x - 4*y);
         const double fS  = 0.5*x/y*gm2calc::f_S(y/x);

         INFO("x = " << x << ", y = " << y
              << ", Phi(x,y,y) = " << phi << ", f_S(y/x) = " << fS);

         CHECK_CLOSE(phi, fS, eps);
      }
   }
}

// Phi(x,y,z) for a small ratio x/z and y/z close to (but below) the
// threshold 1 - 2*sqrt(x/z), where lambda^2(x/z,y/z) changes sign.
// Reference values calculated with mpmath at 150 digits precision
// from Eqs (68)-(70) of arxiv:1607.06292 .
TEST_CASE("test_Phi_small_argument")
{
   const double eps = 1e-13;

   struct Data { double x, y, z, phi; };

   const Data data[] = {
      { 1e-4  , 0.96 , 1  , 0.0068978360528041762 },
      { 2.1e-4, 0.966, 1  , 0.0017562247361990283 },
      { 3e-5  , 0.988, 1  , 0.00015430040210274179 },
      { 1e-4  , 0.5  , 1  , 1.8849280156062942 },
      { 1e-4  , 1    , 1.2, 0.20382051414475164 },
      // THDM: Phi(xH, xHp, cw2) with mH = 6000, mH+ = 5900 GeV
      { 4329.4320693126267, 4186.3202870214593, 0.77698677467321657, 9.0309648795194332 },
      // THDM: Phi(xH, xHp, cw2) with mH = 8000, mH+ = 7900 GeV
      { 7696.7681232224474, 7505.5515401611397, 0.77698677467321657, 9.5243020341005778 },
   };

   for (const auto& d: data) {
      INFO("x = " << d.x << ", y = " << d.y << ", z = " << d.z);
      CHECK_CLOSE(gm2calc::Phi(d.x, d.y, d.z), d.phi, eps);
      // Phi is symmetric in its arguments
      CHECK_CLOSE(gm2calc::Phi(d.z, d.x, d.y), d.phi, eps);
      CHECK_CLOSE(gm2calc::Phi(d.y, d.z, d.x), d.phi, eps);
   }
}

// Fa(x,y) and Fb(x,y) for x ~ y, for small arguments and around the
// switch points of the implementation
// Reference values calculated with mpmath at 150 digits precision
TEST_CASE("test_Fa_Fb_near_degenerate")
{
   const double eps = 1e-13;

   struct Data { double x, y, fa, fb; };

   const Data data[] = {
      { 1.005  , 1.00500999, 0.24801045573881145, 0.082835326946938484 },
      { 0.991  , 0.99100999, 0.25363887707114651, 0.084240994748171571 },
      { 1.009  , 1.00900999, 0.24643813377673284, 0.082440873865616637 },
      { 1      , 1.0000099 , 0.24999802001633486, 0.08333283833660031  },
      { 1e-12  , 1.1e-12   , 9.5310179796600077e+11, 25.08260913824634 },
      { 1e-06  , 1.01e-06  , 994997.15358189265, 11.31060237945763 },
      { 1e-06  , 2e-06     , 693112.39268981024, 10.929324719195721 },
      { 1e-06  , 1.1e-05   , 239758.49302391925, 9.6782060813122295 },
      { 0.0001 , 0.00011   , 9509.0220143997272, 6.6668615702118446 },
      { 0.5    , 0.5000001 , 0.72893522469677559, 0.18070975923765221 },
      { 0.6    , 0.7       , 0.49245040279442243, 0.13693508938750872 },
      { 0.98   , 0.9800196 , 0.25820055075490865, 0.085373089460445735 },
      { 0.98   , 0.980098  , 0.25818406071610511, 0.085369008391317819 },
      { 1.4    , 1.3       , 0.15371838626549888, 0.057544795061303494 },
      { 1.5    , 1.4999999 , 0.12899186301085531, 0.050233083248218393 },
      { 100    , 100.01    , 4.9082632722903888e-5, 4.4466681972682803e-5 },
   };

   for (const auto& d: data) {
      INFO("x = " << d.x << ", y = " << d.y);
      CHECK_CLOSE(gm2calc::Fa(d.x, d.y), d.fa, eps);
      CHECK_CLOSE(gm2calc::Fa(d.y, d.x), d.fa, eps);
      CHECK_CLOSE(gm2calc::Fb(d.x, d.y), d.fb, eps);
      CHECK_CLOSE(gm2calc::Fb(d.y, d.x), d.fb, eps);
   }
}

TEST_CASE("test_zero_arguments")
{
   const double eps = 1e-15;

   // Fb(0,y) = (1/2 - G4(y))/y is finite
   CHECK_CLOSE(gm2calc::Fb(0.0, 1.0), 1.0/3, eps);
   CHECK_CLOSE(gm2calc::Fb(0.0, 2.0), 0.19314718055994531, eps);
   CHECK_CLOSE(gm2calc::Fb(0.5, 0.0), 0.54517744447956248, eps);
   CHECK_CLOSE(gm2calc::G4(0.0), 0.5, eps);

   // Fa(0,y) and F3C(0) diverge logarithmically
   CHECK(std::isinf(gm2calc::Fa(0.0, 1.0)));
   CHECK(gm2calc::F3C(0.0) == -std::numeric_limits<double>::infinity());

   // F2C(x) and F4C(x) diverge logarithmically for x -> 0, but where
   // x can vanish they are multiplied by a factor ~ sqrt(x), so 0 is
   // returned
   CHECK(gm2calc::F2C(0.0) == 0.0);
   CHECK(gm2calc::F4C(0.0) == 0.0);
}

// f_CSl(z) and FCWl(x,y) for large arguments
// Reference values calculated with mpmath at 150 digits precision
TEST_CASE("test_f_CSl_FCWl_large_argument")
{
   const double eps = 1e-13;

   struct Data { double z, fCSl, FCWl_zz, FCWl_zz101; };

   const Data data[] = {
      { 20 , 15.653535611835647, -0.49839125652366642, -0.49912276102069208 },
      { 1e3, 751.29080606090069, -1.1246810047553486 , -1.1255038683211525  },
      { 1e4, 7501.6740272363296, -1.5074338594384288 , -1.5082609938520745  },
      { 1e5, 75002.057719879993, -1.8910624603230362 , -1.8918901919800776  },
   };

   for (const auto& d: data) {
      INFO("z = " << d.z);
      CHECK_CLOSE(gm2calc::f_CSl(d.z), d.fCSl, eps);
      CHECK_CLOSE(gm2calc::FCWl(d.z, d.z), d.FCWl_zz, eps);
      CHECK_CLOSE(gm2calc::FCWl(d.z, 1.01*d.z), d.FCWl_zz101, eps);
   }

   // continuity at the switch to the series representation
   const double z0 = 10;
   CHECK_CLOSE(gm2calc::f_CSl(z0*(1 - 1e-12)), gm2calc::f_CSl(z0*(1 + 1e-12)), 1e-11);
   CHECK_CLOSE(gm2calc::FCWl(z0*(1 - 1e-12), z0*(1 - 1e-12)),
               gm2calc::FCWl(z0*(1 + 1e-12), z0*(1 + 1e-12)), 1e-11);
}

// FCWu and FCWd for xu ~ yu (and xd ~ yd), i.e. M_H+ ~ M_W
// Reference values calculated with mpmath at 150 digits precision
TEST_CASE("test_FCWu_FCWd_degenerate")
{
   const double eps = 1e-10;
   const double qu = 2./3, qd = -1./3;

   struct Data { double xu, xd, yu, yd, fu, fd; };

   const Data data[] = {
      { 0.3 , 0.1 , 0.3                   , 0.1                    , -0.3472504917017492 , 0.0062580822476632404 },
      { 0.3 , 0.1 , 0.29998500074996250187, 0.099995000249987500625, -0.34724622243923875, 0.0062579867006913732 },
      { 2   , 0.5 , 2                     , 0.5                    , -0.77166834966612927, 0.012218562193058053  },
      { 0.04, 1e-4, 0.04                  , 1e-4                   , -0.11046992803429144, 1.0501674251385031e-5 },
   };

   for (const auto& d: data) {
      INFO("xu = " << d.xu << ", xd = " << d.xd << ", yu = " << d.yu << ", yd = " << d.yd);
      CHECK_CLOSE(gm2calc::FCWu(d.xu, d.xd, d.yu, d.yd, qu, qd), d.fu, eps);
      CHECK_CLOSE(gm2calc::FCWd(d.xu, d.xd, d.yu, d.yd, qu, qd), d.fd, eps);
   }
}

// The 1-loop functions F1C, ..., F4N and G3, G4 are calculated from
// Pade approximants around x = 1 for |x - 1| < 0.4 (F) and
// |x - 1| < 0.5 (G).  This test checks that the Pade approximants and
// the exact expressions agree at the boundaries of these windows.
TEST_CASE("test_Pade_window_boundaries")
{
   const double eps = 1e-12;
   const double dx = 1e-14;

   struct Func { const char* name; double (*f)(double); double window; };

   const Func funcs[] = {
      {"F1C", gm2calc::F1C, 0.4}, {"F2C", gm2calc::F2C, 0.4},
      {"F3C", gm2calc::F3C, 0.4}, {"F4C", gm2calc::F4C, 0.4},
      {"F1N", gm2calc::F1N, 0.4}, {"F2N", gm2calc::F2N, 0.4},
      {"F3N", gm2calc::F3N, 0.4}, {"F4N", gm2calc::F4N, 0.4},
      {"G3" , gm2calc::G3 , 0.5}, {"G4" , gm2calc::G4 , 0.5},
   };

   for (const auto& fn: funcs) {
      for (const double x0: {1 - fn.window, 1 + fn.window}) {
         const double f_in = fn.f(x0*(1 + (x0 < 1 ? dx : -dx)));
         const double f_out = fn.f(x0*(1 + (x0 < 1 ? -dx : dx)));
         INFO(std::string(fn.name) << "(" << x0 << "): inside = " << f_in << ", outside = " << f_out);
         CHECK_CLOSE(f_in, f_out, eps);
      }
   }
}


// Asymptotic behaviour of the loop functions, which is independent of
// the implementation:
//
// * Barr-Zee loop functions f_PS(z) and f_S(z), see e.g. Chang, Keung,
//   Kao, Yuan, arxiv:hep-ph/9302263 and Cheung, Chou, Kong,
//   arxiv:hep-ph/0103183:
//
//      z -> 0:   f_PS(z) = z (log(z)^2 + Pi^2/3) + O(z^2 log(z)^2)
//                f_S(z)  = -z (log(z)^2 + 2 log(z) + 4 + Pi^2/3) + O(z^2 log(z)^2)
//      z -> oo:  f_PS(z) = log(z) + 2 + O(log(z)/z)
//                f_S(z)  = -2/3 log(z) - 13/9 + O(log(z)/z)
//
// * F2C(x) for x -> 0: F2C(x) = -3 log(x) - 9/2 + O(x log(x)), which
//   yields the well-known 1-loop contribution of a light-scalar
//   exchange (S = h, H) in the 2HDM, proportional to
//   log(m_S^2/m_mu^2) - 7/6.
TEST_CASE("asymptotic_limits")
{
   const double pi2 = 9.8696044010893586; // Pi^2

   {
      const double z = 1e-6;
      const double lz = std::log(z);
      CHECK_CLOSE(gm2calc::f_PS(z), z*(lz*lz + pi2/3), 1e-5);
      CHECK_CLOSE(gm2calc::f_S(z), -z*(lz*lz + 2*lz + 4 + pi2/3), 1e-5);
      CHECK_CLOSE(gm2calc::F2C(z), -3*lz - 4.5, 1e-5);
   }

   {
      const double z = 1e6;
      const double lz = std::log(z);
      CHECK_CLOSE(gm2calc::f_PS(z), lz + 2, 1e-6);
      CHECK_CLOSE(gm2calc::f_S(z), -2./3*lz - 13./9, 1e-6);
   }
}


// FCWu and FCWd for a massless quark in the loop.  If the quark that
// couples to the external Higgs boson (u in FCWu, d in FCWd) is
// massless, the functions vanish.  If its partner is massless, the
// functions have a smooth limit, which is approached like
// delta*log(delta)^2 with delta the squared mass ratio of the quarks.
TEST_CASE("test_FCWu_FCWd_massless_quark")
{
   const double qu = 2./3, qd = -1./3;
   const double mHp2 = 440.0*440.0, mw2 = 80.38*80.38;
   const double delta = 1e-16;

   for (const double mq: {173.0, 4.18, 1.27}) {
      const double x = mq*mq/mHp2, y = mq*mq/mw2;

      INFO("mq = " << mq);

      // massless coupling quark
      CHECK(gm2calc::FCWu(0, x, 0, y, qu, qd) == 0);
      CHECK(gm2calc::FCWd(x, 0, y, 0, qu, qd) == 0);
      CHECK(gm2calc::FCWu(0, 0, 0, 0, qu, qd) == 0);
      CHECK(gm2calc::FCWd(0, 0, 0, 0, qu, qd) == 0);

      // massless partner quark
      CHECK_CLOSE(gm2calc::FCWu(x, 0, y, 0, qu, qd),
                  gm2calc::FCWu(x, delta*x, y, delta*y, qu, qd), 1e-10);
      CHECK_CLOSE(gm2calc::FCWd(0, x, 0, y, qu, qd),
                  gm2calc::FCWd(delta*x, x, delta*y, y, qu, qd), 1e-10);
   }
}
