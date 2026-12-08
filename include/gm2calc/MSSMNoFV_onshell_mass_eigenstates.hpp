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
 * @file MSSMNoFV_onshell_mass_eigenstates.hpp
 *
 * @brief contains class for MSSMNoFV with routines needed to solve EWSB
 *        and determine the pole masses and mixings
 *
 * This file was generated at Wed 22 Jul 2015 18:14:31 with FlexibleSUSY
 * 1.2.1 (git commit: v1.2.1-49-gfc4c300) and SARAH 4.5.8 .
 */

#ifndef GM2_MSSMNoFV_ONSHELL_MASS_EIGENSTATES_HPP
#define GM2_MSSMNoFV_ONSHELL_MASS_EIGENSTATES_HPP

#include "MSSMNoFV_onshell_soft_parameters.hpp"
#include "MSSMNoFV_onshell_physical.hpp"
#include "MSSMNoFV_onshell_problems.hpp"

#include <iosfwd>

#include <Eigen/Core>

namespace gm2calc {

/**
 * @class MSSMNoFV_onshell_mass_eigenstates
 * @brief model class with routines determine masses, mixings and EWSB
 */
class MSSMNoFV_onshell_mass_eigenstates : public MSSMNoFV_onshell_soft_parameters {
public:
   virtual ~MSSMNoFV_onshell_mass_eigenstates() = default;

   void print(std::ostream&) const override;

   void calculate_DRbar_masses();
   /// copies the DR-bar masses and mixing matrices to the struct of pole masses
   void copy_DRbar_masses_to_pole_masses();
   /// enable/disable force output (print warnings instead of throwing exceptions)
   void do_force_output(bool);
   /// returns true if force output is enabled
   bool do_force_output() const;
   void reorder_DRbar_masses();
   void reorder_pole_masses();
   void set_physical(const MSSMNoFV_onshell_physical&);
   const MSSMNoFV_onshell_physical& get_physical() const;
   MSSMNoFV_onshell_physical& get_physical();
   const MSSMNoFV_onshell_problems& get_problems() const;
   MSSMNoFV_onshell_problems& get_problems();
   /// solves the tree-level EWSB conditions for mHd2 and mHu2, returns 0 on success
   int solve_ewsb_tree_level();
   /// solves the EWSB conditions (at tree level) for mHd2 and mHu2, returns 0 on success
   int solve_ewsb();

   double get_MVG() const { return MVG; }
   double get_MGlu() const { return MGlu; }
   double get_MVP() const { return MVP; }
   double get_MVZ() const { return MVZ; }
   double get_MFd() const { return MFd; }
   double get_MFs() const { return MFs; }
   double get_MFb() const { return MFb; }
   double get_MFu() const { return MFu; }
   double get_MFc() const { return MFc; }
   double get_MFt() const { return MFt; }
   double get_MFve() const { return MFve; }
   double get_MFvm() const { return MFvm; }
   double get_MFvt() const { return MFvt; }
   double get_MFe() const { return MFe; }
   double get_MFm() const { return MFm; }
   double get_MFtau() const { return MFtau; }
   double get_MSveL() const { return MSveL; }
   double get_MSvmL() const { return MSvmL; }
   double get_MSvtL() const { return MSvtL; }
   const Eigen::Array<double,2,1>& get_MSd() const { return MSd; }
   double get_MSd(int i) const { return MSd(i); }
   const Eigen::Array<double,2,1>& get_MSu() const { return MSu; }
   double get_MSu(int i) const { return MSu(i); }
   const Eigen::Array<double,2,1>& get_MSe() const { return MSe; }
   double get_MSe(int i) const { return MSe(i); }
   const Eigen::Array<double,2,1>& get_MSm() const { return MSm; }
   double get_MSm(int i) const { return MSm(i); }
   const Eigen::Array<double,2,1>& get_MStau() const { return MStau; }
   double get_MStau(int i) const { return MStau(i); }
   const Eigen::Array<double,2,1>& get_MSs() const { return MSs; }
   double get_MSs(int i) const { return MSs(i); }
   const Eigen::Array<double,2,1>& get_MSc() const { return MSc; }
   double get_MSc(int i) const { return MSc(i); }
   const Eigen::Array<double,2,1>& get_MSb() const { return MSb; }
   double get_MSb(int i) const { return MSb(i); }
   const Eigen::Array<double,2,1>& get_MSt() const { return MSt; }
   double get_MSt(int i) const { return MSt(i); }
   const Eigen::Array<double,2,1>& get_Mhh() const { return Mhh; }
   double get_Mhh(int i) const { return Mhh(i); }
   const Eigen::Array<double,2,1>& get_MAh() const { return MAh; }
   double get_MAh(int i) const { return MAh(i); }
   const Eigen::Array<double,2,1>& get_MHpm() const { return MHpm; }
   double get_MHpm(int i) const { return MHpm(i); }
   const Eigen::Array<double,4,1>& get_MChi() const { return MChi; }
   double get_MChi(int i) const { return MChi(i); }
   const Eigen::Array<double,2,1>& get_MCha() const { return MCha; }
   double get_MCha(int i) const { return MCha(i); }
   double get_MVWm() const { return MVWm; }


   Eigen::Array<double,1,1> get_MChargedHiggs() const;
   Eigen::Array<double,1,1> get_MPseudoscalarHiggs() const;

   const Eigen::Matrix<double,2,2>& get_ZD() const { return ZD; }
   double get_ZD(int i, int k) const { return ZD(i,k); }
   const Eigen::Matrix<double,2,2>& get_ZU() const { return ZU; }
   double get_ZU(int i, int k) const { return ZU(i,k); }
   const Eigen::Matrix<double,2,2>& get_ZE() const { return ZE; }
   double get_ZE(int i, int k) const { return ZE(i,k); }
   const Eigen::Matrix<double,2,2>& get_ZM() const { return ZM; }
   double get_ZM(int i, int k) const { return ZM(i,k); }
   const Eigen::Matrix<double,2,2>& get_ZTau() const { return ZTau; }
   double get_ZTau(int i, int k) const { return ZTau(i,k); }
   const Eigen::Matrix<double,2,2>& get_ZS() const { return ZS; }
   double get_ZS(int i, int k) const { return ZS(i,k); }
   const Eigen::Matrix<double,2,2>& get_ZC() const { return ZC; }
   double get_ZC(int i, int k) const { return ZC(i,k); }
   const Eigen::Matrix<double,2,2>& get_ZB() const { return ZB; }
   double get_ZB(int i, int k) const { return ZB(i,k); }
   const Eigen::Matrix<double,2,2>& get_ZT() const { return ZT; }
   double get_ZT(int i, int k) const { return ZT(i,k); }
   const Eigen::Matrix<double,2,2>& get_ZH() const { return ZH; }
   double get_ZH(int i, int k) const { return ZH(i,k); }
   const Eigen::Matrix<double,2,2>& get_ZA() const { return ZA; }
   double get_ZA(int i, int k) const { return ZA(i,k); }
   const Eigen::Matrix<double,2,2>& get_ZP() const { return ZP; }
   double get_ZP(int i, int k) const { return ZP(i,k); }
   const Eigen::Matrix<std::complex<double>,4,4>& get_ZN() const { return ZN; }
   const std::complex<double>& get_ZN(int i, int k) const { return ZN(i,k); }
   const Eigen::Matrix<std::complex<double>,2,2>& get_UM() const { return UM; }
   const std::complex<double>& get_UM(int i, int k) const { return UM(i,k); }
   const Eigen::Matrix<std::complex<double>,2,2>& get_UP() const { return UP; }
   const std::complex<double>& get_UP(int i, int k) const { return UP(i,k); }

   void set_PhaseGlu(std::complex<double> PhaseGlu_) { PhaseGlu = PhaseGlu_; }
   std::complex<double> get_PhaseGlu() const { return PhaseGlu; }

   double get_mass_matrix_VG() const; ///< returns tree-level DR-bar squared mass matrix of the gluon
   void calculate_MVG(); ///< calculates tree-level DR-bar mass of the gluon
   double get_mass_matrix_Glu() const; ///< returns tree-level DR-bar mass matrix of the gluino
   void calculate_MGlu(); ///< calculates tree-level DR-bar mass of the gluino
   double get_mass_matrix_VP() const; ///< returns tree-level DR-bar squared mass matrix of the photon
   void calculate_MVP(); ///< calculates tree-level DR-bar mass of the photon
   double get_mass_matrix_VZ() const; ///< returns tree-level DR-bar squared mass matrix of the Z boson
   void calculate_MVZ(); ///< calculates tree-level DR-bar mass of the Z boson
   double get_mass_matrix_Fd() const; ///< returns tree-level DR-bar mass matrix of the down quark
   void calculate_MFd(); ///< calculates tree-level DR-bar mass of the down quark
   double get_mass_matrix_Fs() const; ///< returns tree-level DR-bar mass matrix of the strange quark
   void calculate_MFs(); ///< calculates tree-level DR-bar mass of the strange quark
   double get_mass_matrix_Fb() const; ///< returns tree-level DR-bar mass matrix of the bottom quark
   void calculate_MFb(); ///< calculates tree-level DR-bar mass of the bottom quark
   double get_mass_matrix_Fu() const; ///< returns tree-level DR-bar mass matrix of the up quark
   void calculate_MFu(); ///< calculates tree-level DR-bar mass of the up quark
   double get_mass_matrix_Fc() const; ///< returns tree-level DR-bar mass matrix of the charm quark
   void calculate_MFc(); ///< calculates tree-level DR-bar mass of the charm quark
   double get_mass_matrix_Ft() const; ///< returns tree-level DR-bar mass matrix of the top quark
   void calculate_MFt(); ///< calculates tree-level DR-bar mass of the top quark
   double get_mass_matrix_Fve() const; ///< returns tree-level DR-bar mass matrix of the electron neutrino
   void calculate_MFve(); ///< calculates tree-level DR-bar mass of the electron neutrino
   double get_mass_matrix_Fvm() const; ///< returns tree-level DR-bar mass matrix of the muon neutrino
   void calculate_MFvm(); ///< calculates tree-level DR-bar mass of the muon neutrino
   double get_mass_matrix_Fvt() const; ///< returns tree-level DR-bar mass matrix of the tau neutrino
   void calculate_MFvt(); ///< calculates tree-level DR-bar mass of the tau neutrino
   double get_mass_matrix_Fe() const; ///< returns tree-level DR-bar mass matrix of the electron
   void calculate_MFe(); ///< calculates tree-level DR-bar mass of the electron
   double get_mass_matrix_Fm() const; ///< returns tree-level DR-bar mass matrix of the muon
   void calculate_MFm(); ///< calculates tree-level DR-bar mass of the muon
   double get_mass_matrix_Ftau() const; ///< returns tree-level DR-bar mass matrix of the tau lepton
   void calculate_MFtau(); ///< calculates tree-level DR-bar mass of the tau lepton
   double get_mass_matrix_SveL() const; ///< returns tree-level DR-bar squared mass matrix of the electron sneutrino
   void calculate_MSveL(); ///< calculates tree-level DR-bar mass of the electron sneutrino
   double get_mass_matrix_SvmL() const; ///< returns tree-level DR-bar squared mass matrix of the muon sneutrino
   void calculate_MSvmL(); ///< calculates tree-level DR-bar mass of the muon sneutrino
   double get_mass_matrix_SvtL() const; ///< returns tree-level DR-bar squared mass matrix of the tau sneutrino
   void calculate_MSvtL(); ///< calculates tree-level DR-bar mass of the tau sneutrino
   Eigen::Matrix<double,2,2> get_mass_matrix_Sd() const; ///< returns tree-level DR-bar squared mass matrix of the down squarks
   void calculate_MSd(); ///< calculates tree-level DR-bar masses and mixing matrix of the down squarks
   Eigen::Matrix<double,2,2> get_mass_matrix_Su() const; ///< returns tree-level DR-bar squared mass matrix of the up squarks
   void calculate_MSu(); ///< calculates tree-level DR-bar masses and mixing matrix of the up squarks
   Eigen::Matrix<double,2,2> get_mass_matrix_Se() const; ///< returns tree-level DR-bar squared mass matrix of the selectrons
   void calculate_MSe(); ///< calculates tree-level DR-bar masses and mixing matrix of the selectrons
   Eigen::Matrix<double,2,2> get_mass_matrix_Sm() const; ///< returns tree-level DR-bar squared mass matrix of the smuons
   void calculate_MSm(); ///< calculates tree-level DR-bar masses and mixing matrix of the smuons
   Eigen::Matrix<double,2,2> get_mass_matrix_Stau() const; ///< returns tree-level DR-bar squared mass matrix of the staus
   void calculate_MStau(); ///< calculates tree-level DR-bar masses and mixing matrix of the staus
   Eigen::Matrix<double,2,2> get_mass_matrix_Ss() const; ///< returns tree-level DR-bar squared mass matrix of the strange squarks
   void calculate_MSs(); ///< calculates tree-level DR-bar masses and mixing matrix of the strange squarks
   Eigen::Matrix<double,2,2> get_mass_matrix_Sc() const; ///< returns tree-level DR-bar squared mass matrix of the charm squarks
   void calculate_MSc(); ///< calculates tree-level DR-bar masses and mixing matrix of the charm squarks
   Eigen::Matrix<double,2,2> get_mass_matrix_Sb() const; ///< returns tree-level DR-bar squared mass matrix of the sbottoms
   void calculate_MSb(); ///< calculates tree-level DR-bar masses and mixing matrix of the sbottoms
   Eigen::Matrix<double,2,2> get_mass_matrix_St() const; ///< returns tree-level DR-bar squared mass matrix of the stops
   void calculate_MSt(); ///< calculates tree-level DR-bar masses and mixing matrix of the stops
   Eigen::Matrix<double,2,2> get_mass_matrix_hh() const; ///< returns tree-level DR-bar squared mass matrix of the CP-even Higgs bosons
   void calculate_Mhh(); ///< calculates tree-level DR-bar masses and mixing matrix of the CP-even Higgs bosons
   Eigen::Matrix<double,2,2> get_mass_matrix_Ah() const; ///< returns tree-level DR-bar squared mass matrix of the CP-odd Higgs bosons (including Goldstone)
   void calculate_MAh(); ///< calculates tree-level DR-bar masses and mixing matrix of the CP-odd Higgs bosons (including Goldstone)
   Eigen::Matrix<double,2,2> get_mass_matrix_Hpm() const; ///< returns tree-level DR-bar squared mass matrix of the charged Higgs bosons (including Goldstone)
   void calculate_MHpm(); ///< calculates tree-level DR-bar masses and mixing matrix of the charged Higgs bosons (including Goldstone)
   Eigen::Matrix<double,4,4> get_mass_matrix_Chi() const; ///< returns tree-level DR-bar mass matrix of the neutralinos
   void calculate_MChi(); ///< calculates tree-level DR-bar masses and mixing matrix of the neutralinos
   Eigen::Matrix<double,2,2> get_mass_matrix_Cha() const; ///< returns tree-level DR-bar mass matrix of the charginos
   void calculate_MCha(); ///< calculates tree-level DR-bar masses and mixing matrices (UM, UP) of the charginos
   double get_mass_matrix_VWm() const; ///< returns tree-level DR-bar squared mass matrix of the W boson
   void calculate_MVWm(); ///< calculates tree-level DR-bar mass of the W boson

   double get_ewsb_eq_hh_1() const; ///< returns tree-level EWSB condition for the down-type Higgs field (zero if EWSB is satisfied)
   double get_ewsb_eq_hh_2() const; ///< returns tree-level EWSB condition for the up-type Higgs field (zero if EWSB is satisfied)

   double ThetaW() const; ///< returns DR-bar weak mixing angle, calculated from g1 and g2
   double v() const;      ///< returns VEV, calculated from the W mass and g2


private:
   bool force_output{false};           ///< switch to force output of pole masses
   MSSMNoFV_onshell_physical physical; ///< contains the pole masses and mixings
   MSSMNoFV_onshell_problems problems; ///< problems

   int solve_ewsb_tree_level_via_soft_higgs_masses();

   // DR-bar masses
   double MVG{0.0};
   double MGlu{0.0};
   double MVP{0.0};
   double MVZ{0.0};
   double MVWm{0.0};
   double MFd{0.0};
   double MFs{0.0};
   double MFb{0.0};
   double MFu{0.0};
   double MFc{0.0};
   double MFt{0.0};
   double MFve{0.0};
   double MFvm{0.0};
   double MFvt{0.0};
   double MFe{0.0};
   double MFm{0.0};
   double MFtau{0.0};
   double MSveL{0.0};
   double MSvmL{0.0};
   double MSvtL{0.0};
   Eigen::Array<double,2,1> MSd{Eigen::Array<double,2,1>::Zero()};
   Eigen::Array<double,2,1> MSu{Eigen::Array<double,2,1>::Zero()};
   Eigen::Array<double,2,1> MSe{Eigen::Array<double,2,1>::Zero()};
   Eigen::Array<double,2,1> MSm{Eigen::Array<double,2,1>::Zero()};
   Eigen::Array<double,2,1> MStau{Eigen::Array<double,2,1>::Zero()};
   Eigen::Array<double,2,1> MSs{Eigen::Array<double,2,1>::Zero()};
   Eigen::Array<double,2,1> MSc{Eigen::Array<double,2,1>::Zero()};
   Eigen::Array<double,2,1> MSb{Eigen::Array<double,2,1>::Zero()};
   Eigen::Array<double,2,1> MSt{Eigen::Array<double,2,1>::Zero()};
   Eigen::Array<double,2,1> Mhh{Eigen::Array<double,2,1>::Zero()};
   Eigen::Array<double,2,1> MAh{Eigen::Array<double,2,1>::Zero()};
   Eigen::Array<double,2,1> MHpm{Eigen::Array<double,2,1>::Zero()};
   Eigen::Array<double,4,1> MChi{Eigen::Array<double,4,1>::Zero()};
   Eigen::Array<double,2,1> MCha{Eigen::Array<double,2,1>::Zero()};

   // DR-bar mixing matrices
   Eigen::Matrix<double,2,2> ZD{Eigen::Matrix<double,2,2>::Zero()};
   Eigen::Matrix<double,2,2> ZU{Eigen::Matrix<double,2,2>::Zero()};
   Eigen::Matrix<double,2,2> ZE{Eigen::Matrix<double,2,2>::Zero()};
   Eigen::Matrix<double,2,2> ZM{Eigen::Matrix<double,2,2>::Zero()};
   Eigen::Matrix<double,2,2> ZTau{Eigen::Matrix<double,2,2>::Zero()};
   Eigen::Matrix<double,2,2> ZS{Eigen::Matrix<double,2,2>::Zero()};
   Eigen::Matrix<double,2,2> ZC{Eigen::Matrix<double,2,2>::Zero()};
   Eigen::Matrix<double,2,2> ZB{Eigen::Matrix<double,2,2>::Zero()};
   Eigen::Matrix<double,2,2> ZT{Eigen::Matrix<double,2,2>::Zero()};
   Eigen::Matrix<double,2,2> ZH{Eigen::Matrix<double,2,2>::Zero()};
   Eigen::Matrix<double,2,2> ZA{Eigen::Matrix<double,2,2>::Zero()};
   Eigen::Matrix<double,2,2> ZP{Eigen::Matrix<double,2,2>::Zero()};
   Eigen::Matrix<std::complex<double>,4,4> ZN{Eigen::Matrix<std::complex<double>,4,4>::Zero()};
   Eigen::Matrix<std::complex<double>,2,2> UM{Eigen::Matrix<std::complex<double>,2,2>::Zero()};
   Eigen::Matrix<std::complex<double>,2,2> UP{Eigen::Matrix<std::complex<double>,2,2>::Zero()};

   // phases
   std::complex<double> PhaseGlu{1.0, 0.0};
};

/// prints parameters, masses and mixings to the stream
std::ostream& operator<<(std::ostream&, const MSSMNoFV_onshell_mass_eigenstates&);

} // namespace gm2calc

#endif
