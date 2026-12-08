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
 * @file THDM.hpp
 * @brief 2HDM model class and the structs for the 2HDM input parameters
 * in the gauge and in the mass basis.
 */

#ifndef GM2_THDM_HPP
#define GM2_THDM_HPP

#include "THDM_mass_eigenstates.hpp"
#include "SM.hpp"

#include <iosfwd>

#include <Eigen/Core>

namespace gm2calc {

namespace thdm {

/**
 * @class Config
 * @brief Configuration options for the THDM
 */
struct Config {
   bool force_output{false};     ///< force output
   bool running_couplings{true}; ///< use running couplings
};

/// Yukawa type of the THDM, see Table 1 in arxiv:1607.06292
enum class Yukawa_type : int {
   type_1 = 1, ///< type I
   type_2,     ///< type II
   type_X,     ///< type X (lepton-specific)
   type_Y,     ///< type Y (flipped)
   aligned,    ///< flavour-aligned THDM
   general     ///< general THDM
};

/** convert int to thdm::Yukawa_type */
Yukawa_type int_to_cpp_yukawa_type(int);

/**
 * @brief THDM input parameters in the gauge basis
 *
 * The parameters zeta_f are only used for the aligned THDM.  The
 * parameters Delta_f are only used if the Yukawa type is not general.
 * The parameters Pi_f are only used for the general THDM.
 */
struct Gauge_basis {
   Yukawa_type yukawa_type{Yukawa_type::type_2}; ///< Yukawa type
   Eigen::Matrix<double,7,1> lambda{Eigen::Matrix<double,7,1>::Zero()}; ///< quartic couplings (lambda_1, ..., lambda_7)
   double tan_beta{0.0}; ///< ratio of the VEVs, v2/v1
   double m122{0.0};     ///< soft Z_2 breaking mass parameter m_{12}^2 (in GeV^2)
   double zeta_u{0.0}; ///< alignment parameter zeta_u (aligned THDM)
   double zeta_d{0.0}; ///< alignment parameter zeta_d (aligned THDM)
   double zeta_l{0.0}; ///< alignment parameter zeta_l (aligned THDM)
   Eigen::Matrix<double,3,3> Delta_u{Eigen::Matrix<double,3,3>::Zero()}; ///< deviation from alignment of the up-type quark Yukawa couplings
   Eigen::Matrix<double,3,3> Delta_d{Eigen::Matrix<double,3,3>::Zero()}; ///< deviation from alignment of the down-type quark Yukawa couplings
   Eigen::Matrix<double,3,3> Delta_l{Eigen::Matrix<double,3,3>::Zero()}; ///< deviation from alignment of the charged lepton Yukawa couplings
   Eigen::Matrix<double,3,3> Pi_u{Eigen::Matrix<double,3,3>::Zero()}; ///< Yukawa couplings of the second Higgs doublet to up-type quarks (general THDM)
   Eigen::Matrix<double,3,3> Pi_d{Eigen::Matrix<double,3,3>::Zero()}; ///< Yukawa couplings of the second Higgs doublet to down-type quarks (general THDM)
   Eigen::Matrix<double,3,3> Pi_l{Eigen::Matrix<double,3,3>::Zero()}; ///< Yukawa couplings of the second Higgs doublet to charged leptons (general THDM)
};

/**
 * @brief THDM input parameters in the mass basis
 *
 * The parameters zeta_f are only used for the aligned THDM.  The
 * parameters Delta_f are only used if the Yukawa type is not general.
 * The parameters Pi_f are only used for the general THDM.
 */
struct Mass_basis {
   Yukawa_type yukawa_type{Yukawa_type::type_2}; ///< Yukawa type
   double mh{0.0};  ///< mass of the light CP-even Higgs boson (in GeV)
   double mH{0.0};  ///< mass of the heavy CP-even Higgs boson (in GeV)
   double mA{0.0};  ///< mass of the CP-odd Higgs boson (in GeV)
   double mHp{0.0}; ///< mass of the charged Higgs boson (in GeV)
   double sin_beta_minus_alpha{0.0}; ///< sin(beta - alpha)
   double lambda_6{0.0}; ///< quartic coupling lambda_6
   double lambda_7{0.0}; ///< quartic coupling lambda_7
   double tan_beta{0.0}; ///< ratio of the VEVs, v2/v1
   double m122{0.0};     ///< soft Z_2 breaking mass parameter m_{12}^2 (in GeV^2)
   double zeta_u{0.0}; ///< alignment parameter zeta_u (aligned THDM)
   double zeta_d{0.0}; ///< alignment parameter zeta_d (aligned THDM)
   double zeta_l{0.0}; ///< alignment parameter zeta_l (aligned THDM)
   Eigen::Matrix<double,3,3> Delta_u{Eigen::Matrix<double,3,3>::Zero()}; ///< deviation from alignment of the up-type quark Yukawa couplings
   Eigen::Matrix<double,3,3> Delta_d{Eigen::Matrix<double,3,3>::Zero()}; ///< deviation from alignment of the down-type quark Yukawa couplings
   Eigen::Matrix<double,3,3> Delta_l{Eigen::Matrix<double,3,3>::Zero()}; ///< deviation from alignment of the charged lepton Yukawa couplings
   Eigen::Matrix<double,3,3> Pi_u{Eigen::Matrix<double,3,3>::Zero()}; ///< Yukawa couplings of the second Higgs doublet to up-type quarks (general THDM)
   Eigen::Matrix<double,3,3> Pi_d{Eigen::Matrix<double,3,3>::Zero()}; ///< Yukawa couplings of the second Higgs doublet to down-type quarks (general THDM)
   Eigen::Matrix<double,3,3> Pi_l{Eigen::Matrix<double,3,3>::Zero()}; ///< Yukawa couplings of the second Higgs doublet to charged leptons (general THDM)
};

} // namespace thdm

/**
 * @class THDM
 * @brief Contains routines to determine the THDM parameters
 */
class THDM : private THDM_mass_eigenstates {
public:
   /// constructs the THDM from parameters in the gauge basis, the SM parameters and the configuration
   THDM(const thdm::Gauge_basis&, const SM& sm_ = SM{}, const thdm::Config& cfg = thdm::Config{});
   /// constructs the THDM from parameters in the mass basis, the SM parameters and the configuration
   THDM(const thdm::Mass_basis&, const SM& sm_ = SM{}, const thdm::Config& cfg = thdm::Config{});

   void print(std::ostream&) const; ///< prints the model parameters and masses to the stream

   double get_zeta_u() const; ///< returns alignment parameter zeta_u, see Table 1 in arxiv:1607.06292 (0 in the general THDM)
   double get_zeta_d() const; ///< returns alignment parameter zeta_d, see Table 1 in arxiv:1607.06292 (0 in the general THDM)
   double get_zeta_l() const; ///< returns alignment parameter zeta_l, see Table 1 in arxiv:1607.06292 (0 in the general THDM)

   Eigen::Matrix<std::complex<double>,3,3> get_yuh() const; ///< returns Yukawa coupling matrix of the light CP-even Higgs boson h to up-type quarks
   Eigen::Matrix<std::complex<double>,3,3> get_yuH() const; ///< returns Yukawa coupling matrix of the heavy CP-even Higgs boson H to up-type quarks
   Eigen::Matrix<std::complex<double>,3,3> get_yuA() const; ///< returns Yukawa coupling matrix of the CP-odd Higgs boson A to up-type quarks
   Eigen::Matrix<std::complex<double>,3,3> get_yuHp() const; ///< returns Yukawa coupling matrix of the charged Higgs boson H^+ to up-type quarks

   Eigen::Matrix<std::complex<double>,3,3> get_ydh() const; ///< returns Yukawa coupling matrix of the light CP-even Higgs boson h to down-type quarks
   Eigen::Matrix<std::complex<double>,3,3> get_ydH() const; ///< returns Yukawa coupling matrix of the heavy CP-even Higgs boson H to down-type quarks
   Eigen::Matrix<std::complex<double>,3,3> get_ydA() const; ///< returns Yukawa coupling matrix of the CP-odd Higgs boson A to down-type quarks
   Eigen::Matrix<std::complex<double>,3,3> get_ydHp() const; ///< returns Yukawa coupling matrix of the charged Higgs boson H^+ to down-type quarks

   Eigen::Matrix<std::complex<double>,3,3> get_ylh() const; ///< returns Yukawa coupling matrix of the light CP-even Higgs boson h to charged leptons
   Eigen::Matrix<std::complex<double>,3,3> get_ylH() const; ///< returns Yukawa coupling matrix of the heavy CP-even Higgs boson H to charged leptons
   Eigen::Matrix<std::complex<double>,3,3> get_ylA() const; ///< returns Yukawa coupling matrix of the CP-odd Higgs boson A to charged leptons
   Eigen::Matrix<std::complex<double>,3,3> get_ylHp() const; ///< returns Yukawa coupling matrix of the charged Higgs boson H^+ to charged leptons

   Eigen::Matrix<double,3,1> get_yuhSM() const; ///< returns Yukawa couplings of the SM Higgs boson to up-type quarks
   Eigen::Matrix<double,3,1> get_ydhSM() const; ///< returns Yukawa couplings of the SM Higgs boson to down-type quarks
   Eigen::Matrix<double,3,1> get_ylhSM() const; ///< returns Yukawa couplings of the SM Higgs boson to charged leptons

   const SM& get_sm() const { return sm; } ///< returns the SM parameters

   void set_tan_beta(double); ///< sets tan(beta) and the VEVs, keeping the total VEV fixed

   using THDM_mass_eigenstates::get_alpha_em;
   using THDM_mass_eigenstates::get_alpha_h;
   using THDM_mass_eigenstates::get_beta;
   using THDM_mass_eigenstates::get_sin_beta_minus_alpha;
   using THDM_mass_eigenstates::get_cos_beta_minus_alpha;
   using THDM_mass_eigenstates::get_eta;
   using THDM_mass_eigenstates::get_tan_beta;
   using THDM_mass_eigenstates::get_v;
   using THDM_mass_eigenstates::get_v_sqr;
   using THDM_mass_eigenstates::get_lambda1;
   using THDM_mass_eigenstates::get_lambda2;
   using THDM_mass_eigenstates::get_lambda3;
   using THDM_mass_eigenstates::get_lambda4;
   using THDM_mass_eigenstates::get_lambda5;
   using THDM_mass_eigenstates::get_lambda6;
   using THDM_mass_eigenstates::get_lambda7;
   using THDM_mass_eigenstates::get_LambdaFive;
   using THDM_mass_eigenstates::get_LambdaSixSeven;
   using THDM_mass_eigenstates::get_m122;
   using THDM_mass_eigenstates::get_g1;
   using THDM_mass_eigenstates::get_g2;
   using THDM_mass_eigenstates::get_Gamma_u;
   using THDM_mass_eigenstates::get_Gamma_d;
   using THDM_mass_eigenstates::get_Gamma_l;
   using THDM_mass_eigenstates::get_Pi_u;
   using THDM_mass_eigenstates::get_Pi_d;
   using THDM_mass_eigenstates::get_Pi_l;
   using THDM_mass_eigenstates::get_v1;
   using THDM_mass_eigenstates::get_v2;
   using THDM_mass_eigenstates::get_Mhh;
   using THDM_mass_eigenstates::get_MAh;
   using THDM_mass_eigenstates::get_MHm;
   using THDM_mass_eigenstates::get_MFu;
   using THDM_mass_eigenstates::get_MFd;
   using THDM_mass_eigenstates::get_MFv;
   using THDM_mass_eigenstates::get_MFe;
   using THDM_mass_eigenstates::get_MVG;
   using THDM_mass_eigenstates::get_MVP;
   using THDM_mass_eigenstates::get_MVWm;
   using THDM_mass_eigenstates::get_MVZ;
   using THDM_mass_eigenstates::get_ZH;
   using THDM_mass_eigenstates::get_ZA;
   using THDM_mass_eigenstates::get_ZP;
   using THDM_mass_eigenstates::get_Vu;
   using THDM_mass_eigenstates::get_Uu;
   using THDM_mass_eigenstates::get_Vd;
   using THDM_mass_eigenstates::get_Ud;
   using THDM_mass_eigenstates::get_Ve;
   using THDM_mass_eigenstates::get_Ue;

   using THDM_mass_eigenstates::get_problems;

private:
   SM sm{};
   thdm::Yukawa_type yukawa_type{thdm::Yukawa_type::type_2};
   double zeta_u{0.0}; ///< alignment parameter
   double zeta_d{0.0}; ///< alignment parameter
   double zeta_l{0.0}; ///< alignment parameter
   Eigen::Matrix<double,3,3> Delta_u{Eigen::Matrix<double,3,3>::Zero()}; ///< deviation from alignment
   Eigen::Matrix<double,3,3> Delta_d{Eigen::Matrix<double,3,3>::Zero()}; ///< deviation from alignment
   Eigen::Matrix<double,3,3> Delta_l{Eigen::Matrix<double,3,3>::Zero()}; ///< deviation from alignment
   thdm::Config config{}; ///< configuration options

   Eigen::Matrix<double,3,1> get_mu(double) const;
   Eigen::Matrix<double,3,1> get_md(double) const;
   Eigen::Matrix<double,3,1> get_ml(double) const;
   Eigen::Matrix<std::complex<double>,3,3> get_rho_u(const Eigen::Matrix<double,3,3>&) const;
   Eigen::Matrix<std::complex<double>,3,3> get_rho_d(const Eigen::Matrix<double,3,3>&) const;
   Eigen::Matrix<std::complex<double>,3,3> get_rho_l(const Eigen::Matrix<double,3,3>&) const;
   void init_gauge_couplings();
   void init_yukawas();
   void set_basis(const thdm::Gauge_basis&);
   void set_basis(const thdm::Mass_basis&);
   void check_sm_input() const;
   void validate() const;
   const char* yukawa_type_to_string() const;
};

/// streaming operator
std::ostream& operator<<(std::ostream&, const THDM&);

} // namespace gm2calc

#endif
