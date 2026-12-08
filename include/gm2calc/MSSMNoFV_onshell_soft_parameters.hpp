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
 * @file MSSMNoFV_onshell_soft_parameters.hpp
 * @brief Soft-breaking parameters of the MSSMNoFV.
 */

#ifndef GM2_MSSMNoFV_ONSHELL_SOFT_PARAMETERS_HPP
#define GM2_MSSMNoFV_ONSHELL_SOFT_PARAMETERS_HPP

#include "MSSMNoFV_onshell_susy_parameters.hpp"

#include <iosfwd>

#include <Eigen/Core>

namespace gm2calc {

/**
 * @class MSSMNoFV_onshell_soft_parameters
 * @brief contains soft-breaking parameters of the MSSMNoFV model
 *
 * Soft-breaking parameters are: soft-breaking squared mass parameters
 * for the sfermions and Higgs dupletts, soft-breaking gaugino mass
 * parameters, soft-breaking trilinear couplings and the BMu
 * parameter.
 */
class MSSMNoFV_onshell_soft_parameters : public MSSMNoFV_onshell_susy_parameters {
public:
   virtual ~MSSMNoFV_onshell_soft_parameters() = default;

   void print(std::ostream&) const override;

   void set_TYd(const Eigen::Matrix<double,3,3>& TYd_) { TYd = TYd_; }
   void set_TYd(int i, int k, double value) { TYd(i,k) = value; }
   void set_TYe(const Eigen::Matrix<double,3,3>& TYe_) { TYe = TYe_; }
   void set_TYe(int i, int k, double value) { TYe(i,k) = value; }
   void set_TYu(const Eigen::Matrix<double,3,3>& TYu_) { TYu = TYu_; }
   void set_TYu(int i, int k, double value) { TYu(i,k) = value; }
   void set_BMu(double BMu_) { BMu = BMu_; }
   void set_mq2(const Eigen::Matrix<double,3,3>& mq2_) { mq2 = mq2_; }
   void set_mq2(int i, int k, double value) { mq2(i,k) = value; }
   void set_ml2(const Eigen::Matrix<double,3,3>& ml2_) { ml2 = ml2_; }
   void set_ml2(int i, int k, double value) { ml2(i,k) = value; }
   void set_mHd2(double mHd2_) { mHd2 = mHd2_; }
   void set_mHu2(double mHu2_) { mHu2 = mHu2_; }
   void set_md2(const Eigen::Matrix<double,3,3>& md2_) { md2 = md2_; }
   void set_md2(int i, int k, double value) { md2(i,k) = value; }
   void set_mu2(const Eigen::Matrix<double,3,3>& mu2_) { mu2 = mu2_; }
   void set_mu2(int i, int k, double value) { mu2(i,k) = value; }
   void set_me2(const Eigen::Matrix<double,3,3>& me2_) { me2 = me2_; }
   void set_me2(int i, int k, double value) { me2(i,k) = value; }
   void set_MassB(double MassB_) { MassB = MassB_; }
   void set_MassWB(double MassWB_) { MassWB = MassWB_; }
   void set_MassG(double MassG_) { MassG = MassG_; }

   const Eigen::Matrix<double,3,3>& get_TYd() const { return TYd; }
   double get_TYd(int i, int k) const { return TYd(i,k); }
   const Eigen::Matrix<double,3,3>& get_TYe() const { return TYe; }
   double get_TYe(int i, int k) const { return TYe(i,k); }
   const Eigen::Matrix<double,3,3>& get_TYu() const { return TYu; }
   double get_TYu(int i, int k) const { return TYu(i,k); }
   double get_BMu() const { return BMu; }
   const Eigen::Matrix<double,3,3>& get_mq2() const { return mq2; }
   double get_mq2(int i, int k) const { return mq2(i,k); }
   const Eigen::Matrix<double,3,3>& get_ml2() const { return ml2; }
   double get_ml2(int i, int k) const { return ml2(i,k); }
   double get_mHd2() const { return mHd2; }
   double get_mHu2() const { return mHu2; }
   const Eigen::Matrix<double,3,3>& get_md2() const { return md2; }
   double get_md2(int i, int k) const { return md2(i,k); }
   const Eigen::Matrix<double,3,3>& get_mu2() const { return mu2; }
   double get_mu2(int i, int k) const { return mu2(i,k); }
   const Eigen::Matrix<double,3,3>& get_me2() const { return me2; }
   double get_me2(int i, int k) const { return me2(i,k); }
   double get_MassB() const { return MassB; }
   double get_MassWB() const { return MassWB; }
   double get_MassG() const { return MassG; }


protected:
   Eigen::Matrix<double,3,3> TYd{Eigen::Matrix<double,3,3>::Zero()}; ///< trilinear down-type squark coupling matrix T_d = A_d Y_d (in GeV)
   Eigen::Matrix<double,3,3> TYe{Eigen::Matrix<double,3,3>::Zero()}; ///< trilinear slepton coupling matrix T_e = A_e Y_e (in GeV)
   Eigen::Matrix<double,3,3> TYu{Eigen::Matrix<double,3,3>::Zero()}; ///< trilinear up-type squark coupling matrix T_u = A_u Y_u (in GeV)
   double BMu{0.0}; ///< soft-breaking bilinear Higgs coupling B mu (in GeV^2)
   Eigen::Matrix<double,3,3> mq2{Eigen::Matrix<double,3,3>::Zero()}; ///< soft-breaking left-handed squark mass parameters squared (in GeV^2)
   Eigen::Matrix<double,3,3> ml2{Eigen::Matrix<double,3,3>::Zero()}; ///< soft-breaking left-handed slepton mass parameters squared (in GeV^2)
   double mHd2{0.0}; ///< soft-breaking down-type Higgs mass parameter squared (in GeV^2)
   double mHu2{0.0}; ///< soft-breaking up-type Higgs mass parameter squared (in GeV^2)
   Eigen::Matrix<double,3,3> md2{Eigen::Matrix<double,3,3>::Zero()}; ///< soft-breaking right-handed down-type squark mass parameters squared (in GeV^2)
   Eigen::Matrix<double,3,3> mu2{Eigen::Matrix<double,3,3>::Zero()}; ///< soft-breaking right-handed up-type squark mass parameters squared (in GeV^2)
   Eigen::Matrix<double,3,3> me2{Eigen::Matrix<double,3,3>::Zero()}; ///< soft-breaking right-handed slepton mass parameters squared (in GeV^2)
   double MassB{0.0}; ///< bino mass parameter M1 (in GeV)
   double MassWB{0.0}; ///< wino mass parameter M2 (in GeV)
   double MassG{0.0}; ///< gluino mass parameter M3 (in GeV)
};

/// prints the SUSY and soft-breaking parameters to the stream
std::ostream& operator<<(std::ostream&, const MSSMNoFV_onshell_soft_parameters&);

} // namespace gm2calc

#endif
