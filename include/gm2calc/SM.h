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

#ifndef GM2_SM_H
#define GM2_SM_H

/**
 * @file SM.h
 * @brief contains declarations of C interface functions for the SM
 *
 * This file contains the declarations for the C interface functions
 * used to set and retrieve the SM parameters and masses.
 */

#ifdef __cplusplus
extern "C" {
#endif

/**
 * @brief Standard Model input parameters
 *
 * Quark masses: mu = {m_u, m_c, m_t^pole}, md = {m_d, m_s, m_b(m_b)},
 * where m_b(m_b) is the bottom quark mass in the SM(5) MS-bar scheme.
 */
struct gm2calc_SM {
   double alpha_em_0;      /**< electromagnetic coupling in the Thomson limit */
   double alpha_em_mz;     /**< electromagnetic coupling at Q = MZ */
   double alpha_s_mz;      /**< strong coupling at Q = MZ */
   double mh;              /**< SM Higgs boson pole mass */
   double mw;              /**< W boson pole mass */
   double mz;              /**< Z boson pole mass */
   double mu[3];           /**< up-type quark masses (u, c, t) */
   double md[3];           /**< down-type quark masses (d, s, b) */
   double mv[3];           /**< neutrino masses */
   double ml[3];           /**< charged lepton pole masses (e, mu, tau) */
   double ckm_real[3][3];  /**< real part of the CKM matrix */
   double ckm_imag[3][3];  /**< imaginary part of the CKM matrix */
};

/** Standard Model input parameters */
typedef struct gm2calc_SM gm2calc_SM;

/** sets the Standard Model parameters to their default values */
void gm2calc_sm_set_to_default(gm2calc_SM*);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif
