/** @file whm.h Documented includes for the Web-Halo Model (WHM) module
 *
 * Web-Halo Model (WHM) of the non-linear matter power spectrum:
 * Brieden, Beutler & Pellejero-Ibanez, arXiv:2508.10902 (MNRAS 547, 2026).
 *
 * The WHM adds to the linear power spectrum the compensated one-object
 * terms of the three orders of the cosmic web (sheets, filaments, haloes):
 *
 *   P_WHM(k,z) = P_lin(k,z) + F_nu * sum_X [ U_X(k) - C_X(k) ],   X in {h, f, s}
 *
 *   U_X(k) = (1/rho_bar) int dnu f_X(nu) M(nu) W_X^2(k,M)          (uncompensated 1-X term)
 *   C_X(k) = (1/rho_bar) int dnu f_X(nu) M(nu) W_X,comp^2(k,M)     (its compensation by the next-lower order)
 *
 *   W_h,comp^2 = W_f^2,   W_f,comp^2 = W_s^2,   W_s,comp^2 = W_s^2 W_t^2(k r_nl),
 *
 * where nu = delta_c(z)/sigma_cold(M,z) is the peak height (sigma of the
 * cold matter field, Lagrangian top hat of radius R), r_nl is the
 * non-linear scale sigma_cold(r_nl,z) = delta_c(z), W_t is the top-hat
 * window, and F_nu = (1 - f_nu)^2 for the total matter spectrum (1 for
 * the cold matter spectrum). delta_c(z) and the virial overdensity
 * Delta_v(z) are the Mead et al. (2017) fits used by HMcode-2020.
 *
 * Multiplicity functions (normalised such that int f_X dnu is the mass
 * fraction in objects of order X):
 * - f_h: Sheth & Tormen (1999) by default, or Warren et al. (2006) or
 *   Despali et al. (2016) (input parameter whm_hmf);
 * - f_f, f_s: Shen et al. (2006), excursion set with the moving barrier
 *   B(nu) = sqrt(a) delta_c [1 + beta (a nu^2)^(-alpha)] of filaments
 *   (alpha = 0.28, beta = -0.012) and sheets (alpha = 0.55, beta = -0.56).
 *
 * Window functions (squared, averaged over orientations):
 * - W_h: NFW profile truncated at the virial radius r_v = R/Delta_v^(1/3),
 *   with the Bullock et al. (2001) concentration (amplitude 4, Dolag et
 *   al. 2004 dark-energy correction) as in HMcode-2020;
 * - W_f^2 = [cos(2kR) - 1 + 2kR Si(2kR)]/(2 (kR)^2) * P_f^2(k): a straight
 *   filament of length 2R (Lagrangian diameter) times a profile factor
 *   for its transverse extent;
 * - W_s^2 = 2 [1 - J_1(2kR)/(kR)]/(kR)^2 * P_s^2(k): a round sheet of
 *   radius R times a profile factor for its thickness;
 * - the profile factors are (input parameter whm_profile) either the
 *   top-hat windows of homogeneous cylinders and slabs of mean virial
 *   density, P_f = W_t(sqrt(5/6) k r_v) and P_s = W_t(2 sqrt5/(3 sqrt3) k r_v)
 *   ('constant_density', paper appendix C), or the NFW window of the halo
 *   of the same mass, P_f = P_s = W_h ('thin_web', the maximally
 *   concentrated case of section 3.4.2 of the paper).
 *
 * The integrals run over a log-spaced mass grid with the trapezoid rule
 * in nu, over the bins up to and including the first one above the
 * precision parameter whm_nu_max. The mass fraction 1 - S_X of each
 * multiplicity function outside the grid is added as objects of the
 * lowest mass ("completion", with the constant-density windows and the
 * top hat W_t(kR) as the sheet compensation, as in WHM-CAMB); it is
 * negligible for the default lower mass limit of 1 Msun/h. The factor
 * F_nu multiplies the integrals and the completion alike (WHM-CAMB
 * leaves it off the completion, which differs only for a high lower mass
 * limit with massive neutrinos).
 *
 * Baryonic feedback (input parameter whm_feedback = hmcode2020): the
 * spectrum is multiplied by the feedback response of HMcode-2020 (Mead
 * et al. 2021), R(k,z) = P_HM^fb / P_HM^dmo, the ratio of the HMcode-2020
 * halo model with its baryon prescription (gas expulsion, star formation
 * and the concentration amplitude B(z), all set by log10T_heat_hmcode =
 * log10(T_AGN/K)) to the same halo model without it. This is the ratio
 * HMcode-2020 applies to its own fitted spectrum (hmcode_version =
 * 2020_baryonic_feedback); here it multiplies the WHM, as in WHM-CAMB's
 * brieden2025_feedback mode. The stored terms are those of the
 * dark-matter-only model, so that with feedback
 * P_nl = R * [P_lin + F_nu sum_X (U_X - C_X)].
 *
 * The published model adds 1-loop Lagrangian perturbation theory outside
 * the Boltzmann code: P_WHM^paper = P_LPT + (P_WHM - P_lin).
 *
 * The module re-uses the HMcode-2020 infrastructure of external/HMcode
 * (cold sigma(R) table, growth tables, dark-energy correction, NFW window,
 * Sheth-Tormen mass function) through hmcode.h. external/HMcode differs
 * from CLASS v3.3.4 only by CAMB's January-2023 low-k fix of the
 * HMcode-2020 feedback response (explanatory.ini, 1.b.3).
 *
 * Structure of one call of whm() (one spectrum, one time):
 *   whm_collapse_parameters  -> delta_c, Delta_v, rho_bar, growth, F_nu
 *   whm_fill_mass_tables     -> struct whm_tables: M, R, r_v, sigma, nu
 *   whm_nonlinear_scale      -> r_nl, k_nl (from the same sigma table)
 *   whm_fill_concentrations  -> c(M)
 *   whm_fill_mass_functions  -> f_h, f_f, f_s, nu cut, quadrature weights, S_X
 *   loop over k (parallel):  whm_fill_windows -> struct whm_windows (all windows over the mass grid)
 *                            whm_terms_single -> U_X, C_X as dot products over the mass grid, plus completion
 *   assembly                 -> P_WHM and the stored terms (enum whm_term in fourier.h).
 *
 * Units: CLASS units throughout (k in 1/Mpc, P and the terms in Mpc^3,
 * masses in Msun, lengths in Mpc). The precision parameters
 * whm_mmin_for_p1h_integral and whm_mmax_for_p1h_integral are in Msun/h,
 * like their HMcode counterparts.
 */

#include "hmcode.h"
#include "trigonometric_integrals.h"

#ifndef __WHM__
#define __WHM__

/**
 * Mass grid and all mass-dependent quantities of the WHM at one time, for one spectrum.
 */

struct whm_tables {

  int size;          /**< number of mass bins (precision parameter whm_nsteps_for_p1h_integral) */
  int index_cut;     /**< number of bins entering the integrals: all bins up to and including the first one with nu > whm_nu_max (WHM-CAMB convention) */

  double * m;        /**< mass [Msun] */
  double * r;        /**< Lagrangian radius R = (3M/(4 pi rho_bar))^(1/3) [Mpc] */
  double * r_virial; /**< virial radius r_v = R / Delta_v^(1/3) [Mpc] */
  double * sigma;    /**< sigma_cold(R,z) */
  double * sigma_f;  /**< sigma_cold(0.01^(1/3) R, z), for the Bullock et al. (2001) formation redshift */
  double * nu;       /**< peak height nu = delta_c(z)/sigma */
  double * conc;     /**< NFW concentration c(M,z) */
  double * f_h;      /**< halo multiplicity function f_h(nu) */
  double * f_f;      /**< filament multiplicity function f_f(nu) */
  double * f_s;      /**< sheet multiplicity function f_s(nu) */
  double * weight;   /**< quadrature weight dnu of each bin (trapezoid rule in nu; zero above index_cut) */

  double z;          /**< redshift */
  double growth;     /**< HMcode growth factor at z, normalised to 1 today */
  double delta_c;    /**< linear collapse threshold delta_c(z) (Mead et al. 2017 fit, with the HMcode-2020 neutrino factor) */
  double Delta_v;    /**< virial overdensity Delta_v(z) with respect to the mean density (Mead et al. 2017 fit) */
  double rho_bar;    /**< comoving mean density of the matter described by this spectrum [Msun/Mpc^3] */
  double f_nu;       /**< neutrino mass fraction Omega_nu/Omega_m */
  double F_nu;       /**< factor on the 1-term sum: (1 - f_nu)^2 for the total matter spectrum, 1 for the cold matter spectrum */
  double r_nl;       /**< non-linear scale, sigma_cold(r_nl,z) = delta_c(z) [Mpc] */
  double S_h;        /**< mass fraction in haloes, int f_h dnu over the whole mass table (clipped at 1) */
  double S_f;        /**< mass fraction in filaments */
  double S_s;        /**< mass fraction in sheets */
};

/**
 * Window functions at one wavenumber k, over the mass grid.
 */

struct whm_windows {

  double * u_h;      /**< NFW window W_h(k,M) (normalised to 1 for k -> 0) */
  double * w_h2;     /**< W_h^2 */
  double * w_f2;     /**< orientation-averaged squared filament window W_f^2(k,M), with the profile factor of whm_profile */
  double * w_s2;     /**< orientation-averaged squared sheet window W_s^2(k,M), with the profile factor of whm_profile */
  double * w_t2;     /**< squared top-hat window W_t^2(k R) at the Lagrangian radius */
  double w_t2_rnl;   /**< squared top-hat window W_t^2(k r_nl) at the non-linear scale */
  double w_f2_completion; /**< W_f^2 of the lowest mass with the constant-density profile, for the completion term */
  double w_s2_completion; /**< W_s^2 of the lowest mass with the constant-density profile, for the completion term */
};

/**
 * Workspace of the WHM: the HMcode workspace (sigma table, growth tables,
 * dark-energy correction) and the mass tables.
 */

struct whm_workspace {

  struct hmcode_workspace * phw;  /**< HMcode workspace, filled by hmcode_workspace_init() and hmcode_fill_sigtab() */
  struct whm_tables tab;          /**< mass tables of the current spectrum and time */
};

/********************************************************************************/

/* @cond INCLUDE_WITH_DOXYGEN */
/*
 * Boilerplate for C++
 */
#ifdef __cplusplus
extern "C" {
#endif

  int whm(
          struct precision *ppr,
          struct background *pba,
          struct perturbations *ppt,
          struct primordial *ppm,
          struct fourier *pfo,
          int index_pk,
          int index_tau,
          double tau,
          double *pk_nl,
          double *terms,
          double **lnpk_l,
          double **ddlnpk_l,
          double *k_nl,
          short *nl_corr_not_computable_at_this_k,
          struct whm_workspace *pww
          );

  int whm_feedback_response(
                            struct precision *ppr,
                            struct background *pba,
                            struct perturbations *ppt,
                            struct primordial *ppm,
                            struct fourier *pfo,
                            int index_pk,
                            int index_tau,
                            double tau,
                            double **lnpk_l,
                            double **ddlnpk_l,
                            double *response,
                            short *nl_corr_not_computable_at_this_k,
                            struct hmcode_workspace *phw
                            );

  int whm_workspace_init(
                         struct precision *ppr,
                         struct fourier *pfo,
                         struct hmcode_workspace *phw,
                         struct whm_workspace *pww
                         );

  int whm_workspace_free(
                         struct whm_workspace *pww
                         );

  int whm_sigma_index_pk(
                         struct fourier *pfo,
                         int index_pk
                         );

  int whm_collapse_parameters(
                              struct background *pba,
                              struct fourier *pfo,
                              struct hmcode_workspace *phw,
                              int index_pk,
                              double tau,
                              struct whm_tables *ptab
                              );

  int whm_sigma_at_r(
                     struct precision *ppr,
                     struct fourier *pfo,
                     struct hmcode_workspace *phw,
                     double r,
                     double *sigma
                     );

  int whm_fill_mass_tables(
                           struct precision *ppr,
                           struct background *pba,
                           struct fourier *pfo,
                           struct hmcode_workspace *phw,
                           struct whm_tables *ptab
                           );

  int whm_nonlinear_scale(
                          struct precision *ppr,
                          struct fourier *pfo,
                          struct hmcode_workspace *phw,
                          struct whm_tables *ptab,
                          double *k_nl,
                          short *nl_corr_not_computable_at_this_k
                          );

  int whm_fill_concentrations(
                              struct precision *ppr,
                              struct background *pba,
                              struct fourier *pfo,
                              struct hmcode_workspace *phw,
                              struct whm_tables *ptab
                              );

  int whm_mass_function_halo(
                             struct fourier *pfo,
                             double nu,
                             double sigma,
                             double *f_h
                             );

  double whm_mass_function_shen(
                                double nu,
                                double a,
                                double alpha,
                                double beta,
                                double amplitude
                                );

  int whm_fill_mass_functions(
                              struct precision *ppr,
                              struct fourier *pfo,
                              struct whm_tables *ptab
                              );

  double whm_window_tophat(
                           double x
                           );

  int whm_window_filament2(
                           struct fourier *pfo,
                           double x,
                           double *w_f2
                           );

  double whm_window_sheet2(
                           double x
                           );

  int whm_windows_alloc(
                        struct fourier *pfo,
                        int size,
                        struct whm_windows *pwin
                        );

  int whm_windows_free(
                       struct whm_windows *pwin
                       );

  int whm_fill_windows(
                       struct fourier *pfo,
                       double k,
                       struct whm_tables *ptab,
                       struct whm_windows *pwin
                       );

  int whm_terms_single(
                       struct fourier *pfo,
                       struct whm_tables *ptab,
                       struct whm_windows *pwin,
                       double *term_at_k
                       );

#ifdef __cplusplus
}
#endif

#endif
/* @endcond */
