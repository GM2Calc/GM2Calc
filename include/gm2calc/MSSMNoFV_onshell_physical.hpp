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
 * @file MSSMNoFV_onshell_physical.hpp
 * @brief Pole masses and mixing matrices of the MSSMNoFV.
 */

#ifndef GM2_MSSMNoFV_ONSHELL_PHYSICAL_HPP
#define GM2_MSSMNoFV_ONSHELL_PHYSICAL_HPP

#include <iosfwd>

#include <Eigen/Core>

namespace gm2calc {

/**
 * @class MSSMNoFV_onshell_physical
 * @brief MSSMNoFV pole masses and corresponding mixings
 */
struct MSSMNoFV_onshell_physical {
   void convert_to_hk();   ///< converts pole masses to HK convention
   void convert_to_slha(); ///< converts pole masses to SLHA convention
   void print(std::ostream&) const; ///< prints pole masses and mixings to the stream

   double MVG{0.0}; ///< gluon mass
   double MGlu{0.0}; ///< gluino pole mass
   double MVP{0.0}; ///< photon mass
   double MVZ{0.0}; ///< Z boson pole mass
   double MVWm{0.0}; ///< W boson pole mass
   double MFd{0.0}; ///< down quark mass
   double MFs{0.0}; ///< strange quark mass
   double MFb{0.0}; ///< bottom quark mass mb(mb) in the SM(5) MS-bar scheme (not the pole mass)
   double MFu{0.0}; ///< up quark mass
   double MFc{0.0}; ///< charm quark mass
   double MFt{0.0}; ///< top quark pole mass
   double MFve{0.0}; ///< electron neutrino mass
   double MFvm{0.0}; ///< muon neutrino mass
   double MFvt{0.0}; ///< tau neutrino mass
   double MFe{0.0}; ///< electron pole mass
   double MFm{0.0}; ///< muon pole mass
   double MFtau{0.0}; ///< tau lepton pole mass
   double MSveL{0.0}; ///< electron sneutrino pole mass
   double MSvmL{0.0}; ///< muon sneutrino pole mass
   double MSvtL{0.0}; ///< tau sneutrino pole mass
   Eigen::Array<double,2,1> MSd{Eigen::Array<double,2,1>::Zero()}; ///< down squark pole masses
   Eigen::Array<double,2,1> MSu{Eigen::Array<double,2,1>::Zero()}; ///< up squark pole masses
   Eigen::Array<double,2,1> MSe{Eigen::Array<double,2,1>::Zero()}; ///< selectron pole masses
   Eigen::Array<double,2,1> MSm{Eigen::Array<double,2,1>::Zero()}; ///< smuon pole masses
   Eigen::Array<double,2,1> MStau{Eigen::Array<double,2,1>::Zero()}; ///< stau pole masses
   Eigen::Array<double,2,1> MSs{Eigen::Array<double,2,1>::Zero()}; ///< strange squark pole masses
   Eigen::Array<double,2,1> MSc{Eigen::Array<double,2,1>::Zero()}; ///< charm squark pole masses
   Eigen::Array<double,2,1> MSb{Eigen::Array<double,2,1>::Zero()}; ///< sbottom pole masses
   Eigen::Array<double,2,1> MSt{Eigen::Array<double,2,1>::Zero()}; ///< stop pole masses
   Eigen::Array<double,2,1> Mhh{Eigen::Array<double,2,1>::Zero()}; ///< CP-even Higgs boson pole masses
   Eigen::Array<double,2,1> MAh{Eigen::Array<double,2,1>::Zero()}; ///< CP-odd Higgs boson pole masses, MAh(0) = Goldstone, MAh(1) = A
   Eigen::Array<double,2,1> MHpm{Eigen::Array<double,2,1>::Zero()}; ///< charged Higgs boson pole masses, MHpm(0) = Goldstone
   Eigen::Array<double,4,1> MChi{Eigen::Array<double,4,1>::Zero()}; ///< neutralino pole masses
   Eigen::Array<double,2,1> MCha{Eigen::Array<double,2,1>::Zero()}; ///< chargino pole masses

   Eigen::Matrix<double,2,2> ZD{Eigen::Matrix<double,2,2>::Zero()}; ///< down squark mixing matrix
   Eigen::Matrix<double,2,2> ZU{Eigen::Matrix<double,2,2>::Zero()}; ///< up squark mixing matrix
   Eigen::Matrix<double,2,2> ZE{Eigen::Matrix<double,2,2>::Zero()}; ///< selectron mixing matrix
   Eigen::Matrix<double,2,2> ZM{Eigen::Matrix<double,2,2>::Zero()}; ///< smuon mixing matrix
   Eigen::Matrix<double,2,2> ZTau{Eigen::Matrix<double,2,2>::Zero()}; ///< stau mixing matrix
   Eigen::Matrix<double,2,2> ZS{Eigen::Matrix<double,2,2>::Zero()}; ///< strange squark mixing matrix
   Eigen::Matrix<double,2,2> ZC{Eigen::Matrix<double,2,2>::Zero()}; ///< charm squark mixing matrix
   Eigen::Matrix<double,2,2> ZB{Eigen::Matrix<double,2,2>::Zero()}; ///< sbottom mixing matrix
   Eigen::Matrix<double,2,2> ZT{Eigen::Matrix<double,2,2>::Zero()}; ///< stop mixing matrix
   Eigen::Matrix<double,2,2> ZH{Eigen::Matrix<double,2,2>::Zero()}; ///< CP-even Higgs boson mixing matrix
   Eigen::Matrix<double,2,2> ZA{Eigen::Matrix<double,2,2>::Zero()}; ///< CP-odd Higgs boson mixing matrix
   Eigen::Matrix<double,2,2> ZP{Eigen::Matrix<double,2,2>::Zero()}; ///< charged Higgs boson mixing matrix
   Eigen::Matrix<std::complex<double>,4,4> ZN{Eigen::Matrix<std::complex<double>,4,4>::Zero()}; ///< neutralino mixing matrix
   Eigen::Matrix<std::complex<double>,2,2> UM{Eigen::Matrix<std::complex<double>,2,2>::Zero()}; ///< negative chargino mixing matrix
   Eigen::Matrix<std::complex<double>,2,2> UP{Eigen::Matrix<std::complex<double>,2,2>::Zero()}; ///< positive chargino mixing matrix
};

/// prints pole masses and mixings to the stream
std::ostream& operator<<(std::ostream&, const MSSMNoFV_onshell_physical&);

} // namespace gm2calc

#endif
