/* ====================================================================
 * This file is part of GM2Calc.
 *
 * GM2Calc is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published
 * by the Free Software Foundation, either version 3 of the License,
 * or (at your option) any later version.
 *
 * GM2Calc is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 * General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with GM2Calc.  If not, see
 * <http://www.gnu.org/licenses/>.
 * ==================================================================== */

#ifndef GM2_THDM_H
#define GM2_THDM_H

/**
 * @file THDM.h
 * @brief contains declarations of C interface functions for the model
 *
 * This file contains the declarations for the C interface functions
 * used to set and retrieve the model parameters and masses.
 */

#include "gm2calc/gm2_error.h"

#ifdef __cplusplus
extern "C" {
#endif

/** THDM configuration options */
struct gm2calc_THDM_config {
   int force_output; /**< force output (0 or 1): print warnings instead of returning an error */
   int running_couplings; /**< use running couplings (0 or 1) */
};
/** THDM configuration options */
typedef struct gm2calc_THDM_config gm2calc_THDM_config;

/** sets the configuration options to their default values */
void gm2calc_thdm_config_set_to_default(gm2calc_THDM_config*);

/** general THDM handle */
struct gm2calc_THDM;
/** general THDM handle */
typedef struct gm2calc_THDM gm2calc_THDM;

/** Yukawa types, see Table 1 in arxiv:1607.06292 */
typedef enum {
   gm2calc_THDM_type_1 = 1, /**< type I */
   gm2calc_THDM_type_2,     /**< type II */
   gm2calc_THDM_type_X,     /**< type X (lepton-specific) */
   gm2calc_THDM_type_Y,     /**< type Y (flipped) */
   gm2calc_THDM_aligned,    /**< flavour-aligned THDM */
   gm2calc_THDM_general,    /**< general THDM */
} gm2calc_THDM_yukawa_type;

/** convert int to gm2calc_THDM_yukawa_type */
gm2calc_THDM_yukawa_type int_to_c_yukawa_type(int);

/** THDM input parameters in the gauge basis */
struct gm2calc_THDM_gauge_basis {
   gm2calc_THDM_yukawa_type yukawa_type; /**< Yukawa type */
   double lambda[7]; /**< quartic couplings lambda_1, ..., lambda_7 */
   double tan_beta; /**< ratio of the VEVs, v2/v1 */
   double m122; /**< soft Z_2 breaking mass parameter m_{12}^2 (in GeV^2) */
   double zeta_u; /**< alignment parameter zeta_u (aligned THDM) */
   double zeta_d; /**< alignment parameter zeta_d (aligned THDM) */
   double zeta_l; /**< alignment parameter zeta_l (aligned THDM) */
   double Delta_u[3][3]; /**< deviation from alignment of the up-type quark Yukawa couplings (Yukawa types 1-5) */
   double Delta_d[3][3]; /**< deviation from alignment of the down-type quark Yukawa couplings (Yukawa types 1-5) */
   double Delta_l[3][3]; /**< deviation from alignment of the charged lepton Yukawa couplings (Yukawa types 1-5) */
   double Pi_u[3][3]; /**< Yukawa couplings of the second Higgs doublet to up-type quarks (general THDM) */
   double Pi_d[3][3]; /**< Yukawa couplings of the second Higgs doublet to down-type quarks (general THDM) */
   double Pi_l[3][3]; /**< Yukawa couplings of the second Higgs doublet to charged leptons (general THDM) */
};
/** THDM input parameters in the gauge basis */
typedef struct gm2calc_THDM_gauge_basis gm2calc_THDM_gauge_basis;

/** THDM input parameters in the mass basis */
struct gm2calc_THDM_mass_basis {
   gm2calc_THDM_yukawa_type yukawa_type; /**< Yukawa type */
   double mh; /**< mass of the light CP-even Higgs boson (in GeV) */
   double mH; /**< mass of the heavy CP-even Higgs boson (in GeV) */
   double mA; /**< mass of the CP-odd Higgs boson (in GeV) */
   double mHp; /**< mass of the charged Higgs boson (in GeV) */
   double sin_beta_minus_alpha; /**< sin(beta - alpha) */
   double lambda_6; /**< quartic coupling lambda_6 */
   double lambda_7; /**< quartic coupling lambda_7 */
   double tan_beta; /**< ratio of the VEVs, v2/v1 */
   double m122; /**< soft Z_2 breaking mass parameter m_{12}^2 (in GeV^2) */
   double zeta_u; /**< alignment parameter zeta_u (aligned THDM) */
   double zeta_d; /**< alignment parameter zeta_d (aligned THDM) */
   double zeta_l; /**< alignment parameter zeta_l (aligned THDM) */
   double Delta_u[3][3]; /**< deviation from alignment of the up-type quark Yukawa couplings (Yukawa types 1-5) */
   double Delta_d[3][3]; /**< deviation from alignment of the down-type quark Yukawa couplings (Yukawa types 1-5) */
   double Delta_l[3][3]; /**< deviation from alignment of the charged lepton Yukawa couplings (Yukawa types 1-5) */
   double Pi_u[3][3]; /**< Yukawa couplings of the second Higgs doublet to up-type quarks (general THDM) */
   double Pi_d[3][3]; /**< Yukawa couplings of the second Higgs doublet to down-type quarks (general THDM) */
   double Pi_l[3][3]; /**< Yukawa couplings of the second Higgs doublet to charged leptons (general THDM) */
};
/** THDM input parameters in the mass basis */
typedef struct gm2calc_THDM_mass_basis gm2calc_THDM_mass_basis;

struct gm2calc_SM;
typedef struct gm2calc_SM gm2calc_SM;

/** allocates a new THDM from input parameters in the gauge basis, returns an error code */
gm2calc_error gm2calc_thdm_new_with_gauge_basis(gm2calc_THDM**, const gm2calc_THDM_gauge_basis*, const gm2calc_SM*, const gm2calc_THDM_config*);

/** allocates a new THDM from input parameters in the mass basis, returns an error code */
gm2calc_error gm2calc_thdm_new_with_mass_basis(gm2calc_THDM**, const gm2calc_THDM_mass_basis*, const gm2calc_SM*, const gm2calc_THDM_config*);

/** deletes a THDM */
void gm2calc_thdm_free(gm2calc_THDM*);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif
