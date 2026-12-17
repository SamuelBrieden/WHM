/** @file whm.c Documented Web-Halo Model (WHM) module
 *
 * Samuel Brieden, 2026
 *
 * Implementation of the web-halo model of Brieden, Beutler &
 * Pellejero-Ibanez (arXiv:2508.10902) as a non-linear method of CLASS
 * (input parameter non_linear = whm). See whm.h for the model summary,
 * the structure of the module and the unit conventions, and
 * explanatory.ini for the input and precision parameters.
 */

#include "whm.h"
#include "fourier.h"
#include "parallel.h"
#include "sys/time.h"

/**
 * Compute the WHM power spectrum and its individual terms at one time,
 * for one spectrum (total matter or cold matter). Same role as hmcode(),
 * with the term output in addition. The sigma_cold(R) table of the
 * HMcode workspace must have been filled before (hmcode_fill_sigtab()
 * with the index returned by whm_sigma_index_pk()). With baryonic
 * feedback (whm_feedback = hmcode2020) the spectrum is multiplied by
 * the HMcode-2020 feedback response (whm_feedback_response()); the
 * terms stay those of the dark-matter-only model.
 *
 * @param ppr        Input: pointer to precision structure
 * @param pba        Input: pointer to background structure
 * @param ppt        Input: pointer to perturbations structure
 * @param ppm        Input: pointer to primordial structure
 * @param pfo        Input: pointer to fourier structure
 * @param index_pk   Input: index of the pk type, either index_pk_m or index_pk_cb
 * @param index_tau  Input: index of tau, at which to compute the nl correction
 * @param tau        Input: tau, at which to compute the nl correction
 * @param pk_nl      Output: non-linear power spectrum pk_nl[index_k] [Mpc^3]
 * @param terms      Output: WHM terms terms[index_term * pfo->k_size + index_k] [Mpc^3], see enum whm_term in fourier.h
 * @param lnpk_l     Input: logarithm of the linear power spectra (extrapolated to high k) for all pk types
 * @param ddlnpk_l   Input: second derivatives of the above with respect to ln k
 * @param k_nl       Output: non-linear scale k_nl = 1/r_nl, with sigma_cold(r_nl) = delta_c [1/Mpc]
 * @param nl_corr_not_computable_at_this_k Output: _TRUE_ if the non-linear scale could not be found at this time
 * @param pww        Input/Output: pointer to the WHM workspace
 * @return the error status
 */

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
        ) {

  struct whm_tables * ptab = &(pww->tab);
  struct hmcode_workspace * phw = pww->phw;
  double *response;
  int index_k;
  int num_threads = 1;
  struct timeval begin, end;
  double elapsed;

  /** - collapse parameters, mean density, growth factor and neutrino factor at this time */

  class_call(whm_collapse_parameters(pba,pfo,phw,index_pk,tau,ptab),
             pfo->error_message,
             pfo->error_message);

  /** - mass grid: masses, Lagrangian and virial radii, sigma_cold(M), nu(M) */

  class_call(whm_fill_mass_tables(ppr,pba,pfo,phw,ptab),
             pfo->error_message,
             pfo->error_message);

  /** - non-linear scale from the same sigma table (stop here if it cannot be found) */

  class_call(whm_nonlinear_scale(ppr,pfo,phw,ptab,k_nl,nl_corr_not_computable_at_this_k),
             pfo->error_message,
             pfo->error_message);

  if (*nl_corr_not_computable_at_this_k == _TRUE_)
    return _SUCCESS_;

  /** - halo concentrations, multiplicity functions, nu cut and quadrature weights */

  class_call(whm_fill_concentrations(ppr,pba,pfo,phw,ptab),
             pfo->error_message,
             pfo->error_message);

  class_call(whm_fill_mass_functions(ppr,pfo,ptab),
             pfo->error_message,
             pfo->error_message);

  /** - loop over k: window functions over the mass grid, then the 1-X terms and their sum */

  class_setup_parallel();

  if (pfo->fourier_verbose>2) {
    num_threads = task_system.GetNumThreads();
    gettimeofday(&begin, 0);
  }

  for (index_k = 0; index_k < pfo->k_size; index_k++){

    class_run_parallel( \
                       =,

                       double declare_list_of_variables_inside_parallel_region(k,pk_lin,sum);
                       double term_at_k[whm_term_size];
                       int index_term;
                       struct whm_windows win;

                       k = pfo->k[index_k];
                       pk_lin = exp(lnpk_l[index_pk][index_k]);

                       class_call(whm_windows_alloc(pfo,ptab->size,&win),
                                  pfo->error_message,
                                  pfo->error_message);

                       class_call(whm_fill_windows(pfo,k,ptab,&win),
                                  pfo->error_message,
                                  pfo->error_message);

                       class_call(whm_terms_single(pfo,ptab,&win,term_at_k),
                                  pfo->error_message,
                                  pfo->error_message);

                       whm_windows_free(&win);

                       /* neutrino factor; the stored terms carry it so that P_nl = P_lin + sum of the stored (U_X - C_X) */
                       for (index_term = 0; index_term < whm_term_size; index_term++) {
                         term_at_k[index_term] *= ptab->F_nu;
                         terms[index_term*pfo->k_size+index_k] = term_at_k[index_term];
                       }

                       sum = (term_at_k[whm_term_halo] - term_at_k[whm_term_halo_comp])
                         + (term_at_k[whm_term_filament] - term_at_k[whm_term_filament_comp])
                         + (term_at_k[whm_term_sheet] - term_at_k[whm_term_sheet_comp]);

                       class_test(pk_lin + sum <= 0.,
                                  pfo->error_message,
                                  "the WHM power spectrum is negative at k = %e 1/Mpc, z = %e (P_lin = %e, sum of the compensated terms = %e)",
                                  k, ptab->z, pk_lin, sum);

                       pk_nl[index_k] = pk_lin + sum;

                       return _SUCCESS_;
                       );
  }

  class_finish_parallel();

  if (pfo->fourier_verbose>2) {
    gettimeofday(&end, 0);
    elapsed = (end.tv_sec - begin.tv_sec) + (end.tv_usec - begin.tv_usec)*1e-6;
    fprintf(stderr,"In %s: time spent in parallel region (loop over k's at tau[%d]= %f) = %.6f s using %d threads\n",
            __func__, index_tau, tau, elapsed, num_threads);
  }

  /** - baryonic feedback: multiply by the HMcode-2020 feedback response (the stored terms stay those of the dark-matter-only model) */

  if (pfo->whm_feedback == whm_feedback_hmcode2020) {

    class_alloc(response,pfo->k_size*sizeof(double),pfo->error_message);

    class_call(whm_feedback_response(ppr,pba,ppt,ppm,pfo,index_pk,index_tau,tau,lnpk_l,ddlnpk_l,
                                     response,nl_corr_not_computable_at_this_k,phw),
               pfo->error_message,
               pfo->error_message);

    if (*nl_corr_not_computable_at_this_k == _TRUE_) {
      free(response);
      return _SUCCESS_;
    }

    for (index_k = 0; index_k < pfo->k_size; index_k++)
      pk_nl[index_k] *= response[index_k];

    free(response);
  }

  /** - print the model parameters at this time */

  if ((pfo->fourier_verbose > 2 && tau==pba->conformal_age) || pfo->fourier_verbose > 3){
    fprintf(stdout, " -> WHM parameters at redshift z = %e for the %s spectrum:\n",
            ptab->z, ((pfo->has_pk_cb == _TRUE_) && (index_pk == pfo->index_pk_cb)) ? "cold matter" : "total matter");
    fprintf(stdout, "    halo mass function, profile:  %s, %s\n",
            (pfo->whm_hmf == whm_hmf_warren) ? "warren" : (pfo->whm_hmf == whm_hmf_despali) ? "despali" : "sheth_tormen",
            (pfo->whm_profile == whm_profile_thin_web) ? "thin_web" : "constant_density");
    if (pfo->whm_feedback == whm_feedback_hmcode2020)
      fprintf(stdout, "    baryonic feedback:            HMcode-2020 response, log10(T_AGN/K) = %g\n", pfo->log10T_heat_hmcode);
    fprintf(stdout, "    f_nu, F_nu:                   %e, %e\n", ptab->f_nu, ptab->F_nu);
    fprintf(stdout, "    delta_c, Delta_v:             %e, %e\n", ptab->delta_c, ptab->Delta_v);
    fprintf(stdout, "    r_nl [Mpc/h], k_nl [h/Mpc]:   %e, %e\n", ptab->r_nl*pba->h, (*k_nl)/pba->h);
    fprintf(stdout, "    mass range [Msun/h]:          %e - %e (%d bins)\n", ptab->m[0]*pba->h, ptab->m[ptab->size-1]*pba->h, ptab->size);
    fprintf(stdout, "    nu range:                     %e - %e (%d bins below the cut at nu = %e)\n", ptab->nu[0], ptab->nu[ptab->size-1], ptab->index_cut, ppr->whm_nu_max);
    fprintf(stdout, "    mass fractions S_h, S_f, S_s: %e, %e, %e\n", ptab->S_h, ptab->S_f, ptab->S_s);
    fprintf(stdout, "    c(M) range:                   %e - %e\n", ptab->conc[ptab->size-1], ptab->conc[0]);
  }

  return _SUCCESS_;
}

/**
 * Feedback response of HMcode-2020 (Mead et al. 2021, arXiv:2009.01858)
 * for the WHM: R(k) = P_HM^fb(k) / P_HM^dmo(k), the ratio of the
 * HMcode-2020 halo model with its baryon prescription
 * (hmcode_version_2020_baryonic: gas expulsion, star formation and the
 * concentration amplitude B(z), all set by log10T_heat_hmcode) to the
 * same halo model without it (hmcode_version_2020_unfitted). It is the
 * ratio by which hmcode() multiplies the fitted HMcode-2020 spectrum
 * when hmcode_version = 2020_baryonic_feedback; here it multiplies the
 * WHM spectrum, as in WHM-CAMB's brieden2025_feedback mode. Both halo
 * models are evaluated by hmcode_compute() on the sigma_cold(R) table
 * filled for the WHM (whm_sigma_pk_type) and with the HMcode workspace,
 * whose per-time quantities they update (their non-linear scale is
 * discarded).
 *
 * @param ppr        Input: pointer to precision structure
 * @param pba        Input: pointer to background structure
 * @param ppt        Input: pointer to perturbations structure
 * @param ppm        Input: pointer to primordial structure
 * @param pfo        Input: pointer to fourier structure
 * @param index_pk   Input: index of the pk type, either index_pk_m or index_pk_cb
 * @param index_tau  Input: index of tau, at which to compute the response
 * @param tau        Input: tau, at which to compute the response
 * @param lnpk_l     Input: logarithm of the linear power spectra (extrapolated to high k) for all pk types
 * @param ddlnpk_l   Input: second derivatives of the above with respect to ln k
 * @param response   Output: feedback response response[index_k] (dimensionless)
 * @param nl_corr_not_computable_at_this_k Output: _TRUE_ if HMcode-2020 could not be evaluated at this time
 * @param phw        Input/Output: pointer to the HMcode workspace
 * @return the error status
 */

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
                          ) {

  double *pk_feedback;
  double *pk_dmonly;
  double k_nl_hmcode;
  enum hmcode_version hm_version = pfo->hm_version;
  int index_k;

  class_alloc(pk_feedback,pfo->k_size*sizeof(double),pfo->error_message);
  class_alloc(pk_dmonly,pfo->k_size*sizeof(double),pfo->error_message);

  /** - the HMcode-2020 halo model with the baryon prescription (numerator) */

  pfo->hm_version = hmcode_version_2020_baryonic;

  class_call(hmcode_compute(ppr,pba,ppt,ppm,pfo,index_pk,index_tau,tau,
                            pk_feedback,lnpk_l,ddlnpk_l,&k_nl_hmcode,
                            nl_corr_not_computable_at_this_k,phw),
             pfo->error_message,
             pfo->error_message);

  /** - the same halo model without it (denominator) */

  if (*nl_corr_not_computable_at_this_k == _FALSE_) {

    pfo->hm_version = hmcode_version_2020_unfitted;

    class_call(hmcode_compute(ppr,pba,ppt,ppm,pfo,index_pk,index_tau,tau,
                              pk_dmonly,lnpk_l,ddlnpk_l,&k_nl_hmcode,
                              nl_corr_not_computable_at_this_k,phw),
               pfo->error_message,
               pfo->error_message);
  }

  pfo->hm_version = hm_version;

  if (*nl_corr_not_computable_at_this_k == _FALSE_) {
    for (index_k = 0; index_k < pfo->k_size; index_k++)
      response[index_k] = pk_feedback[index_k]/pk_dmonly[index_k];
  }

  free(pk_feedback);
  free(pk_dmonly);

  return _SUCCESS_;
}

/**
 * Allocate the WHM workspace (the mass tables) and attach the HMcode workspace.
 *
 * @param ppr  Input: pointer to precision structure
 * @param pfo  Input: pointer to fourier structure
 * @param phw  Input: pointer to the (initialised) HMcode workspace
 * @param pww  Output: pointer to the WHM workspace
 * @return the error status
 */

int whm_workspace_init(
                       struct precision *ppr,
                       struct fourier *pfo,
                       struct hmcode_workspace *phw,
                       struct whm_workspace *pww
                       ) {

  struct whm_tables * ptab = &(pww->tab);
  int size = ppr->whm_nsteps_for_p1h_integral;

  class_test(size < 4,
             pfo->error_message,
             "whm_nsteps_for_p1h_integral = %d is too small, at least 4 mass bins are needed",
             size);

  class_test(ppr->whm_mmax_for_p1h_integral <= ppr->whm_mmin_for_p1h_integral,
             pfo->error_message,
             "whm_mmax_for_p1h_integral = %e must be larger than whm_mmin_for_p1h_integral = %e",
             ppr->whm_mmax_for_p1h_integral, ppr->whm_mmin_for_p1h_integral);

  pww->phw = phw;

  ptab->size = size;
  ptab->index_cut = size;

  class_alloc(ptab->m,        size*sizeof(double), pfo->error_message);
  class_alloc(ptab->r,        size*sizeof(double), pfo->error_message);
  class_alloc(ptab->r_virial, size*sizeof(double), pfo->error_message);
  class_alloc(ptab->sigma,    size*sizeof(double), pfo->error_message);
  class_alloc(ptab->sigma_f,  size*sizeof(double), pfo->error_message);
  class_alloc(ptab->nu,       size*sizeof(double), pfo->error_message);
  class_alloc(ptab->conc,     size*sizeof(double), pfo->error_message);
  class_alloc(ptab->f_h,      size*sizeof(double), pfo->error_message);
  class_alloc(ptab->f_f,      size*sizeof(double), pfo->error_message);
  class_alloc(ptab->f_s,      size*sizeof(double), pfo->error_message);
  class_alloc(ptab->weight,   size*sizeof(double), pfo->error_message);

  return _SUCCESS_;
}

/**
 * Free the WHM workspace.
 *
 * @param pww  Input: pointer to the WHM workspace
 * @return the error status
 */

int whm_workspace_free(
                       struct whm_workspace *pww
                       ) {

  struct whm_tables * ptab = &(pww->tab);

  free(ptab->m);
  free(ptab->r);
  free(ptab->r_virial);
  free(ptab->sigma);
  free(ptab->sigma_f);
  free(ptab->nu);
  free(ptab->conc);
  free(ptab->f_h);
  free(ptab->f_f);
  free(ptab->f_s);
  free(ptab->weight);

  return _SUCCESS_;
}

/**
 * Index of the linear spectrum from which the cold sigma(R) table is built
 * for a given output spectrum (input parameter whm_sigma_pk_type):
 * 'correction' (default) passes the index of the output spectrum, so that
 * hmcode_fill_sigtab() applies the EH99 cold/total correction to the total
 * matter spectrum (as WHM-CAMB does); 'cb' always passes the index of the
 * exact cold spectrum. Without massive neutrinos both are the same.
 *
 * @param pfo       Input: pointer to fourier structure
 * @param index_pk  Input: index of the output spectrum
 * @return the index of the spectrum to pass to hmcode_fill_sigtab()
 */

int whm_sigma_index_pk(
                       struct fourier *pfo,
                       int index_pk
                       ) {

  if ((pfo->has_pk_cb == _TRUE_) && (pfo->whm_sigma_pk_type == whm_sigma_pk_cb))
    return pfo->index_pk_cb;
  else
    return index_pk;
}

/**
 * Collapse parameters, mean density, growth factor and neutrino factor at
 * one time, for one spectrum. The collapse threshold delta_c(z) and the
 * virial overdensity Delta_v(z) are the Mead et al. (2017) fits with the
 * neutrino factors of HMcode-2020, evaluated exactly as in hmcode_compute().
 *
 * @param pba       Input: pointer to background structure
 * @param pfo       Input: pointer to fourier structure
 * @param phw       Input: pointer to the HMcode workspace (growth tables)
 * @param index_pk  Input: index of the output spectrum
 * @param tau       Input: conformal time
 * @param ptab      Output: pointer to the WHM tables (scalar members)
 * @return the error status
 */

int whm_collapse_parameters(
                            struct background *pba,
                            struct fourier *pfo,
                            struct hmcode_workspace *phw,
                            int index_pk,
                            double tau,
                            struct whm_tables *ptab
                            ) {

  struct hmcode_growth * phg = phw->phg;
  double * pvecback;
  double * head;
  int last_index = 0;
  double a_at_tau, a, b, h;
  double scale_indep_growth, accumulated_growth, Om_norad;
  double dv_x, dv_y, delta_c, Delta_v;
  double Omega0_m, rho_crit_today_in_msun_mpc3;

  /** - redshift */

  class_alloc(pvecback,pba->bg_size*sizeof(double),pfo->error_message);

  class_call(background_at_tau(pba,tau,long_info,inter_normal,&last_index,pvecback),
             pba->error_message,
             pfo->error_message);

  a_at_tau = pvecback[pba->index_bg_a];
  free(pvecback);

  ptab->z = 1./a_at_tau-1.;

  /** - mean density and neutrino factor: total matter for index_pk_m, cold matter for index_pk_cb (as in HMcode) */

  ptab->f_nu = pba->Omega0_ncdm_tot/pba->Omega0_m;
  Omega0_m = pba->Omega0_m;

  if ((pfo->has_pk_cb == _TRUE_) && (index_pk == pfo->index_pk_cb)) {
    Omega0_m = Omega0_m - pba->Omega0_ncdm_tot;
    ptab->F_nu = 1.;
  }
  else {
    ptab->F_nu = pow(1.-ptab->f_nu,2);
  }

  /* critical density today, rho_c = 3 H0^2 / (8 pi G), in Msun/Mpc^3 */
  rho_crit_today_in_msun_mpc3 = 3.*pow(1.e5*pba->h, 2)/8./_PI_/_G_*_Mpc_over_m_/_M_SUN_;
  ptab->rho_bar = rho_crit_today_in_msun_mpc3*Omega0_m;

  /** - growth factor and the growth-history quantities of the Mead et al. (2017) fits, from the HMcode growth tables */

  last_index = 0;

  class_call(array_spline_hunt(phg->a_table,
                               phg->a_size,
                               a_at_tau,
                               &last_index,
                               &h,
                               &a,
                               &b,
                               pfo->error_message),
             pfo->error_message,
             pfo->error_message);

  ptab->growth = array_spline_eval(phg->normgrowth_table,phg->ddnormgrowth_table,last_index,last_index+1,h,a,b);

  head = phg->growth_table+last_index*phg->gt_size;
  scale_indep_growth = array_spline_eval(head+phg->index_gt_g,head+phg->index_gt_ddg,0,phg->gt_size,h,a,b);
  accumulated_growth = array_spline_eval(head+phg->index_gt_intg,head+phg->index_gt_ddintg,0,phg->gt_size,h,a,b);
  Om_norad = array_spline_eval(head+phg->index_gt_Omnorad,head+phg->index_gt_ddOmnorad,0,phg->gt_size,h,a,b);

  /** - delta_c(z) and Delta_v(z): Mead et al. (2017) fits as in HMcode-2020 (hmcode_compute()) */

  dv_x = scale_indep_growth;
  dv_y = accumulated_growth*(1.+ptab->z);

  delta_c = 1.;
  delta_c = delta_c + (-0.0069 - 0.0208 * (1.-dv_x) + 0.0312 * (1.-dv_x) * (1.-dv_x) + 0.0021 * (1.-dv_y))*pow(log10(Om_norad),1);
  delta_c = delta_c + (+0.0001 - 0.0647 * (1.-dv_x) - 0.0417 * (1.-dv_x) * (1.-dv_x) + 0.0646 * (1.-dv_y))*pow(log10(Om_norad),0);
  ptab->delta_c = delta_c*((3./20.)*pow(12.*_PI_,2./3.))*(1.-0.041*ptab->f_nu);

  Delta_v = 1.;
  Delta_v = Delta_v + (-0.79 - 10.17 * (1.-dv_x) + 2.51 * (1.-dv_x) * (1.-dv_x) +  6.51 * (1.-dv_y))*pow(log10(Om_norad),1);
  Delta_v = Delta_v + (-1.89 +  0.38 * (1.-dv_x) + 18.8 * (1.-dv_x) * (1.-dv_x) - 15.87 * (1.-dv_y))*pow(log10(Om_norad),2);
  ptab->Delta_v = Delta_v*(18.*_PI_*_PI_)*(1.+0.763*ptab->f_nu);

  return _SUCCESS_;
}

/**
 * sigma_cold(R) interpolated from the HMcode sigma table.
 *
 * @param ppr    Input: pointer to precision structure
 * @param pfo    Input: pointer to fourier structure
 * @param phw    Input: pointer to the HMcode workspace (sigma table)
 * @param r      Input: radius [Mpc]
 * @param sigma  Output: sigma_cold(R)
 * @return the error status
 */

int whm_sigma_at_r(
                   struct precision *ppr,
                   struct fourier *pfo,
                   struct hmcode_workspace *phw,
                   double r,
                   double *sigma
                   ) {

  int last_index = 0;

  class_test((r < phw->rtab[0]) || (r > phw->rtab[ppr->n_hmcode_tables-1]),
             pfo->error_message,
             "the radius R = %e Mpc is outside the sigma(R) table [%e, %e] Mpc; adjust rmin_for_sigtab / rmax_for_sigtab or the WHM mass range",
             r, phw->rtab[0], phw->rtab[ppr->n_hmcode_tables-1]);

  class_call(array_interpolate_spline(phw->rtab,
                                      ppr->n_hmcode_tables,
                                      phw->stab,
                                      phw->ddstab,
                                      1,
                                      r,
                                      &last_index,
                                      sigma,
                                      1,
                                      pfo->error_message),
             pfo->error_message,
             pfo->error_message);

  return _SUCCESS_;
}

/**
 * Fill the mass grid: masses, Lagrangian and virial radii, sigma_cold(M)
 * and sigma_cold(0.01^(1/3) R), peak height nu.
 *
 * @param ppr   Input: pointer to precision structure
 * @param pba   Input: pointer to background structure
 * @param pfo   Input: pointer to fourier structure
 * @param phw   Input: pointer to the HMcode workspace (sigma table)
 * @param ptab  Input/Output: pointer to the WHM tables
 * @return the error status
 */

int whm_fill_mass_tables(
                         struct precision *ppr,
                         struct background *pba,
                         struct fourier *pfo,
                         struct hmcode_workspace *phw,
                         struct whm_tables *ptab
                         ) {

  int index_mass;
  double mmin, mmax, fraction, m, r;

  /* mass range (unit conversion from Msun/h to Msun) */
  mmin = ppr->whm_mmin_for_p1h_integral/pba->h;
  mmax = ppr->whm_mmax_for_p1h_integral/pba->h;

  /* radius fraction (0.01)^(1/3) for the Bullock et al. (2001) formation redshift */
  fraction = pow(0.01, 1./3.);

  for (index_mass=0; index_mass<ptab->size; index_mass++) {

    m = exp(log(mmin)+log(mmax/mmin)*index_mass/(ptab->size-1));
    r = pow(3.*m/(4.*_PI_*ptab->rho_bar), 1./3.);

    ptab->m[index_mass] = m;
    ptab->r[index_mass] = r;
    ptab->r_virial[index_mass] = r/pow(ptab->Delta_v, 1./3.);

    class_call(whm_sigma_at_r(ppr,pfo,phw,r,&(ptab->sigma[index_mass])),
               pfo->error_message,
               pfo->error_message);

    class_call(whm_sigma_at_r(ppr,pfo,phw,r*fraction,&(ptab->sigma_f[index_mass])),
               pfo->error_message,
               pfo->error_message);

    ptab->nu[index_mass] = ptab->delta_c/ptab->sigma[index_mass];
  }

  return _SUCCESS_;
}

/**
 * Non-linear scale r_nl, defined by sigma_cold(r_nl,z) = delta_c(z), found
 * by bisection on the same sigma(R) table that defines nu(M), between the
 * two mass bins that bracket nu = 1.
 *
 * @param ppr   Input: pointer to precision structure
 * @param pfo   Input: pointer to fourier structure
 * @param phw   Input: pointer to the HMcode workspace (sigma table)
 * @param ptab  Input/Output: pointer to the WHM tables (sets r_nl)
 * @param k_nl  Output: k_nl = 1/r_nl [1/Mpc]
 * @param nl_corr_not_computable_at_this_k Output: _TRUE_ if nu = 1 is not bracketed by the mass table or k_nl exceeds k_max
 * @return the error status
 */

int whm_nonlinear_scale(
                        struct precision *ppr,
                        struct fourier *pfo,
                        struct hmcode_workspace *phw,
                        struct whm_tables *ptab,
                        double *k_nl,
                        short *nl_corr_not_computable_at_this_k
                        ) {

  const double nu_nl = 1.;
  int index_nl, counter;
  double r1, r2, r_nl, sigma_nl, diff;

  /** - the mass table must bracket the non-linear scale */

  if ((ptab->nu[0] > nu_nl) || (ptab->nu[ptab->size-1] < nu_nl)) {
    if (pfo->fourier_verbose>0)
      fprintf(stdout, " -> [WARNING:] the WHM mass table does not bracket the non-linear scale at z = %e (nu from %e to %e).\n    Decrease whm_mmin_for_p1h_integral or increase whm_mmax_for_p1h_integral.\n",
              ptab->z, ptab->nu[0], ptab->nu[ptab->size-1]);
    *nl_corr_not_computable_at_this_k = _TRUE_;
    return _SUCCESS_;
  }

  class_call(array_search_bisect(ptab->size,ptab->nu,nu_nl,&index_nl,pfo->error_message),
             pfo->error_message,
             pfo->error_message);

  /** - bisection between the bracketing radii (sigma decreases with R) */

  r1 = ptab->r[index_nl];     /* nu(r1) <= 1, i.e. sigma(r1) >= delta_c */
  r2 = ptab->r[index_nl+1];   /* nu(r2) >  1, i.e. sigma(r2) <  delta_c */
  counter = 0;

  do {
    r_nl = 0.5*(r1+r2);

    class_call(whm_sigma_at_r(ppr,pfo,phw,r_nl,&sigma_nl),
               pfo->error_message,
               pfo->error_message);

    diff = sigma_nl - ptab->delta_c;

    if (diff > 0.)
      r1 = r_nl;
    else
      r2 = r_nl;

    counter++;

    class_test(counter > _MAX_IT_,
               pfo->error_message,
               "could not find the non-linear scale within the maximum allowed number of iterations");

  } while (fabs(diff) > ppr->hmcode_tol_sigma);

  ptab->r_nl = r_nl;
  *k_nl = 1./r_nl;

  if (*k_nl > pfo->k[pfo->k_size-1])
    *nl_corr_not_computable_at_this_k = _TRUE_;
  else
    *nl_corr_not_computable_at_this_k = _FALSE_;

  return _SUCCESS_;
}

/**
 * NFW concentrations c(M,z) of Bullock et al. (2001) with amplitude 4 and
 * the Dolag et al. (2004) dark-energy correction, exactly as in the
 * HMcode-2020 code path without the fitted feedback amplitude
 * (hmcode_version_2020_unfitted in hmcode_compute()).
 *
 * @param ppr   Input: pointer to precision structure
 * @param pba   Input: pointer to background structure
 * @param pfo   Input: pointer to fourier structure
 * @param phw   Input: pointer to the HMcode workspace (growth tables, dark-energy correction)
 * @param ptab  Input/Output: pointer to the WHM tables (sets conc)
 * @return the error status
 */

int whm_fill_concentrations(
                            struct precision *ppr,
                            struct background *pba,
                            struct fourier *pfo,
                            struct hmcode_workspace *phw,
                            struct whm_tables *ptab
                            ) {

  const double B_bullock = 4.;
  struct hmcode_growth * phg = phw->phg;
  int index_mass;
  int last_index = 0;
  double g_lcdm, DEcorr, g_form, a_form, z_form, a, b, h;

  /** - dark-energy correction factor: [g_wCDM(z_inf)/g_LCDM(z_inf)]^1.5 g_LCDM(z)/g(z) */

  class_call(hmcode_growint(ppr,pba,pfo,1./(1.+ptab->z),-1.,0.,&g_lcdm),
             pfo->error_message,
             pfo->error_message);

  DEcorr = phw->dark_energy_correction*g_lcdm/ptab->growth;

  for (index_mass=0; index_mass<ptab->size; index_mass++) {

    /** - formation redshift z_f: D(z_f) sigma_cold(0.01^(1/3) R, z=0) = delta_c(z), i.e. D(z_f)/D(z) sigma_cold(0.01^(1/3) R, z) = delta_c(z) */

    g_form = ptab->delta_c*ptab->growth/ptab->sigma_f[index_mass];
    if (g_form > 1.) g_form = 1.;

    class_call(array_spline_hunt(phg->normgrowth_table,
                                 phg->a_size,
                                 g_form,
                                 &last_index,
                                 &h,
                                 &a,
                                 &b,
                                 pfo->error_message),
               pfo->error_message,
               pfo->error_message);

    a_form = array_spline_eval(phg->a_table,phg->dda_table,last_index,last_index+1,h,a,b);
    z_form = 1./a_form-1.;

    if (z_form < ptab->z)
      ptab->conc[index_mass] = B_bullock;
    else
      ptab->conc[index_mass] = B_bullock*(1.+z_form)/(1.+ptab->z);

    if (ptab->z < pfo->z_infinity)
      ptab->conc[index_mass] *= DEcorr;
  }

  return _SUCCESS_;
}

/**
 * Halo multiplicity function f_h(nu), normalised such that int f_h dnu is
 * the mass fraction in haloes (input parameter whm_hmf).
 *
 * @param pfo    Input: pointer to fourier structure
 * @param nu     Input: peak height nu = delta_c/sigma
 * @param sigma  Input: sigma_cold(M)
 * @param f_h    Output: f_h(nu)
 * @return the error status
 */

int whm_mass_function_halo(
                           struct fourier *pfo,
                           double nu,
                           double sigma,
                           double *f_h
                           ) {

  /* Warren et al. (2006): f(sigma) = A (sigma^-alpha + beta) exp(-gamma/sigma^2) per d ln(1/sigma) */
  const double warren_A = 0.7234, warren_alpha = 1.625, warren_beta = 0.2538, warren_gamma = 1.1982;

  /* Despali et al. (2016): Sheth-Tormen form with the parameters fitted at the virial overdensity */
  const double despali_A = 0.262903, despali_a = 0.7689, despali_p = 0.2536, despali_nu_min = 0.066;

  switch (pfo->whm_hmf) {

  case whm_hmf_sheth_tormen:
    /* Sheth & Tormen (1999) with A = 0.21616, a = 0.707, p = 0.3 */
    class_call(hmcode_halomassfunction(nu,f_h),
               pfo->error_message,
               pfo->error_message);
    break;

  case whm_hmf_warren:
    /* d ln(1/sigma) = dnu/nu converts f(sigma) to f_h(nu) */
    *f_h = warren_A*(pow(sigma,-warren_alpha)+warren_beta)*exp(-warren_gamma/(sigma*sigma))/nu;
    break;

  case whm_hmf_despali:
    /* set to zero below nu = 0.066, as in WHM-CAMB */
    if (nu < despali_nu_min)
      *f_h = 0.;
    else
      *f_h = despali_A*(1.+pow(despali_a*nu*nu,-despali_p))*exp(-despali_a*nu*nu/2.);
    break;
  }

  return _SUCCESS_;
}

/**
 * Multiplicity function of Shen et al. (2006): first-crossing distribution
 * of the excursion set with the moving barrier
 * B(nu) = sqrt(a) delta_c [1 + beta (a nu^2)^(-alpha)],
 *
 *   f(nu) = A exp(-a nu^2 [1 + beta (a nu^2)^(-alpha)]^2 / 2)
 *             x {1 + beta (a nu^2)^(-alpha) sum_{n=0}^{5} (-1)^n binom(alpha, n)},
 *
 * in the approximation of Sheth & Tormen (2002) with the Taylor series of
 * the barrier truncated at fifth order, as in Shen et al. and WHM-CAMB.
 * Clipped at zero where the truncated series is negative (large nu of the
 * sheet function).
 *
 * @param nu         Input: peak height
 * @param a          Input: barrier parameter a (0.707 for all orders)
 * @param alpha      Input: shape of the moving barrier
 * @param beta       Input: amplitude of the moving part of the barrier
 * @param amplitude  Input: normalisation A
 * @return f(nu)
 */

double whm_mass_function_shen(
                              double nu,
                              double a,
                              double alpha,
                              double beta,
                              double amplitude
                              ) {

  double x, series, f;

  /* beta (a nu^2)^(-alpha): departure of the barrier from the constant Sheth-Tormen barrier */
  x = beta*pow(a*nu*nu,-alpha);

  /* sum_{n=0}^{5} (-1)^n binom(alpha, n) */
  series = 1.
    - alpha
    + alpha*(alpha-1.)/2.
    - alpha*(alpha-1.)*(alpha-2.)/6.
    + alpha*(alpha-1.)*(alpha-2.)*(alpha-3.)/24.
    - alpha*(alpha-1.)*(alpha-2.)*(alpha-3.)*(alpha-4.)/120.;

  f = amplitude*exp(-a*nu*nu*(1.+x)*(1.+x)/2.)*(1.+x*series);

  return (f > 0.) ? f : 0.;
}

/**
 * Fill the multiplicity functions of haloes (whm_hmf), filaments and
 * sheets (Shen et al. 2006) on the mass grid, find the nu cut and set the
 * quadrature weights (trapezoid rule in nu over the bins below the cut),
 * and compute the mass fractions S_X over the whole table (used by the
 * completion term).
 *
 * @param ppr   Input: pointer to precision structure
 * @param pfo   Input: pointer to fourier structure
 * @param ptab  Input/Output: pointer to the WHM tables
 * @return the error status
 */

int whm_fill_mass_functions(
                            struct precision *ppr,
                            struct fourier *pfo,
                            struct whm_tables *ptab
                            ) {

  /* Shen et al. (2006) barrier parameters: a = 0.707 for all orders; filaments alpha = 0.28, beta = -0.012;
     sheets alpha = 0.55, beta = -0.56; amplitudes as in WHM-CAMB (0.639 of Shen et al. divided by the integral
     of the truncated series), which normalise both functions to unit integral over nu */
  const double shen_a = 0.707;
  const double filament_alpha = 0.28, filament_beta = -0.012, filament_amplitude = 0.639/0.951401;
  const double sheet_alpha = 0.55, sheet_beta = -0.56, sheet_amplitude = 0.639/1.0122;

  int index_mass;
  double nu_lower, nu_upper;

  /** - multiplicity functions */

  for (index_mass=0; index_mass<ptab->size; index_mass++) {

    class_call(whm_mass_function_halo(pfo,ptab->nu[index_mass],ptab->sigma[index_mass],&(ptab->f_h[index_mass])),
               pfo->error_message,
               pfo->error_message);

    ptab->f_f[index_mass] = whm_mass_function_shen(ptab->nu[index_mass],shen_a,filament_alpha,filament_beta,filament_amplitude);
    ptab->f_s[index_mass] = whm_mass_function_shen(ptab->nu[index_mass],shen_a,sheet_alpha,sheet_beta,sheet_amplitude);
  }

  /** - integration range: all bins up to and including the first one with nu > whm_nu_max (WHM-CAMB convention) */

  ptab->index_cut = ptab->size;

  for (index_mass=0; index_mass<ptab->size; index_mass++) {
    if (ptab->nu[index_mass] > ppr->whm_nu_max) {
      ptab->index_cut = index_mass+1;
      break;
    }
  }

  class_test(ptab->index_cut < 2,
             pfo->error_message,
             "the nu cut whm_nu_max = %e leaves fewer than two mass bins in the WHM integrals (nu of the lowest bin = %e)",
             ppr->whm_nu_max, ptab->nu[0]);

  /** - trapezoid weights in nu: each bin owns the interval between the mid-points to its neighbours */

  for (index_mass=0; index_mass<ptab->size; index_mass++) {

    if (index_mass < ptab->index_cut) {
      nu_lower = (index_mass == 0) ? ptab->nu[0] : 0.5*(ptab->nu[index_mass-1]+ptab->nu[index_mass]);
      nu_upper = (index_mass == ptab->index_cut-1) ? ptab->nu[ptab->index_cut-1] : 0.5*(ptab->nu[index_mass]+ptab->nu[index_mass+1]);
      ptab->weight[index_mass] = nu_upper-nu_lower;
    }
    else {
      ptab->weight[index_mass] = 0.;
    }
  }

  /** - mass fractions over the whole table (trapezoid rule), clipped at one */

  ptab->S_h = 0.;
  ptab->S_f = 0.;
  ptab->S_s = 0.;

  for (index_mass=0; index_mass<ptab->size-1; index_mass++) {
    ptab->S_h += 0.5*(ptab->f_h[index_mass]+ptab->f_h[index_mass+1])*(ptab->nu[index_mass+1]-ptab->nu[index_mass]);
    ptab->S_f += 0.5*(ptab->f_f[index_mass]+ptab->f_f[index_mass+1])*(ptab->nu[index_mass+1]-ptab->nu[index_mass]);
    ptab->S_s += 0.5*(ptab->f_s[index_mass]+ptab->f_s[index_mass+1])*(ptab->nu[index_mass+1]-ptab->nu[index_mass]);
  }

  if (ptab->S_h > 1.) ptab->S_h = 1.;
  if (ptab->S_f > 1.) ptab->S_f = 1.;
  if (ptab->S_s > 1.) ptab->S_s = 1.;

  return _SUCCESS_;
}

/**
 * Top-hat window W_t(x) = 3 (sin x - x cos x)/x^3 of a homogeneous sphere
 * of radius R (x = kR), with its series for small arguments where the
 * closed form cancels catastrophically.
 *
 * @param x  Input: k R
 * @return W_t(x)
 */

double whm_window_tophat(
                         double x
                         ) {

  if (x < 1.e-2)
    return 1. - x*x/10. + pow(x,4)/280. - pow(x,6)/15120.;
  else
    return 3.*(sin(x)-x*cos(x))/(x*x*x);
}

/**
 * Squared window of a straight filament of length 2R, averaged over its
 * orientations: [cos(2x) - 1 + 2x Si(2x)] / (2 x^2), x = kR, with its
 * series for small arguments. This is the line factor of W_f^2; the
 * profile factor of the transverse extent is applied in
 * whm_fill_windows().
 *
 * @param pfo   Input: pointer to fourier structure
 * @param x     Input: k R
 * @param w_f2  Output: the orientation-averaged squared window
 * @return the error status
 */

int whm_window_filament2(
                         struct fourier *pfo,
                         double x,
                         double *w_f2
                         ) {

  double si;

  if (x < 1.e-2) {
    *w_f2 = 1. - x*x/9. + 2.*pow(x,4)/225. - pow(x,6)/2205.;
  }
  else {
    class_call(sine_integral(2.*x,&si,pfo->error_message),
               pfo->error_message,
               pfo->error_message);
    *w_f2 = (cos(2.*x)-1.+2.*x*si)/(2.*x*x);
  }

  return _SUCCESS_;
}

/**
 * Squared window of a round sheet of radius R, averaged over its
 * orientations: 2 [1 - J_1(2x)/x] / x^2, x = kR, with J_1 the Bessel
 * function of the first kind (j1() of the C math library) and the series
 * for small arguments. This is the disk factor of W_s^2; the profile
 * factor of the thickness is applied in whm_fill_windows().
 *
 * @param x  Input: k R
 * @return the orientation-averaged squared window
 */

double whm_window_sheet2(
                         double x
                         ) {

  if (x < 1.e-2)
    return 1. - x*x/6. + pow(x,4)/72. - pow(x,6)/1440.;
  else
    return 2.*(1.-j1(2.*x)/x)/(x*x);
}

/**
 * Allocate the window arrays over the mass grid.
 *
 * @param pfo   Input: pointer to fourier structure
 * @param size  Input: number of mass bins
 * @param pwin  Output: pointer to the window structure
 * @return the error status
 */

int whm_windows_alloc(
                      struct fourier *pfo,
                      int size,
                      struct whm_windows *pwin
                      ) {

  class_alloc(pwin->u_h,  size*sizeof(double), pfo->error_message);
  class_alloc(pwin->w_h2, size*sizeof(double), pfo->error_message);
  class_alloc(pwin->w_f2, size*sizeof(double), pfo->error_message);
  class_alloc(pwin->w_s2, size*sizeof(double), pfo->error_message);
  class_alloc(pwin->w_t2, size*sizeof(double), pfo->error_message);

  return _SUCCESS_;
}

/**
 * Free the window arrays.
 *
 * @param pwin  Input: pointer to the window structure
 * @return the error status
 */

int whm_windows_free(
                     struct whm_windows *pwin
                     ) {

  free(pwin->u_h);
  free(pwin->w_h2);
  free(pwin->w_f2);
  free(pwin->w_s2);
  free(pwin->w_t2);

  return _SUCCESS_;
}

/**
 * All window functions at one wavenumber, for the mass bins entering the
 * integrals: the NFW window of haloes; the filament and sheet windows
 * (line of length 2R and disk of radius R at the Lagrangian radius R,
 * times the squared profile factor of the transverse extent selected by
 * whm_profile: top hats of the homogeneous cylinder and slab of mean
 * virial density, or the NFW window of the halo of the same mass for the
 * thin web); the top hat at R; and the constant-density filament and
 * sheet windows of the lowest mass for the completion term.
 *
 * @param pfo   Input: pointer to fourier structure
 * @param k     Input: wavenumber [1/Mpc]
 * @param ptab  Input: pointer to the WHM tables
 * @param pwin  Output: pointer to the window structure
 * @return the error status
 */

int whm_fill_windows(
                     struct fourier *pfo,
                     double k,
                     struct whm_tables *ptab,
                     struct whm_windows *pwin
                     ) {

  /* radii of the homogeneous cylinder (filament) and slab (sheet) of mean virial density, in units of the virial radius (paper appendix C) */
  const double radius_filament = sqrt(5./6.);
  const double radius_sheet = 2.*sqrt(5.)/(3.*sqrt(3.));

  int index_mass;
  double window, line2, disk2, profile_f, profile_s;

  for (index_mass=0; index_mass<ptab->index_cut; index_mass++) {

    /* NFW halo, truncated at the virial radius */
    class_call(hmcode_window_nfw(pfo,k,ptab->r_virial[index_mass],ptab->conc[index_mass],&window),
               pfo->error_message,
               pfo->error_message);

    pwin->u_h[index_mass] = window;
    pwin->w_h2[index_mass] = window*window;

    /* line and disk factors of the filament and sheet windows at the Lagrangian radius */
    class_call(whm_window_filament2(pfo,k*ptab->r[index_mass],&line2),
               pfo->error_message,
               pfo->error_message);

    disk2 = whm_window_sheet2(k*ptab->r[index_mass]);

    /* profile factors of the transverse extent */
    if (pfo->whm_profile == whm_profile_thin_web) {
      profile_f = pwin->u_h[index_mass];
      profile_s = pwin->u_h[index_mass];
    }
    else {
      profile_f = whm_window_tophat(radius_filament*k*ptab->r_virial[index_mass]);
      profile_s = whm_window_tophat(radius_sheet*k*ptab->r_virial[index_mass]);
    }

    pwin->w_f2[index_mass] = line2*profile_f*profile_f;
    pwin->w_s2[index_mass] = disk2*profile_s*profile_s;

    /* top hat at the Lagrangian radius */
    window = whm_window_tophat(k*ptab->r[index_mass]);
    pwin->w_t2[index_mass] = window*window;

    /* completion term: constant-density windows of the lowest mass, independent of whm_profile (WHM-CAMB convention) */
    if (index_mass == 0) {
      profile_f = whm_window_tophat(radius_filament*k*ptab->r_virial[0]);
      profile_s = whm_window_tophat(radius_sheet*k*ptab->r_virial[0]);
      pwin->w_f2_completion = line2*profile_f*profile_f;
      pwin->w_s2_completion = disk2*profile_s*profile_s;
    }
  }

  /* top hat at the non-linear scale */
  window = whm_window_tophat(k*ptab->r_nl);
  pwin->w_t2_rnl = window*window;

  return _SUCCESS_;
}

/**
 * The 1-X terms at one wavenumber as dot products over the mass grid:
 * the uncompensated term U_X and the compensation C_X of each order
 * (see whm.h), without the neutrino factor. The mass fraction 1 - S_X of
 * each multiplicity function outside the mass table is added as objects
 * of the lowest mass, with the constant-density windows and the top hat
 * W_t(kR) as the sheet compensation (completion, WHM-CAMB convention;
 * negligible for the default lower mass limit, relevant above ~1e7 Msun/h).
 *
 * @param pfo        Input: pointer to fourier structure
 * @param ptab       Input: pointer to the WHM tables
 * @param pwin       Input: pointer to the windows at this wavenumber
 * @param term_at_k  Output: term_at_k[index_term] [Mpc^3], see enum whm_term in fourier.h
 * @return the error status
 */

int whm_terms_single(
                     struct fourier *pfo,
                     struct whm_tables *ptab,
                     struct whm_windows *pwin,
                     double *term_at_k
                     ) {

  int index_mass, index_term;
  double wm;

  for (index_term=0; index_term<whm_term_size; index_term++)
    term_at_k[index_term] = 0.;

  /** - integrals over the mass grid */

  for (index_mass=0; index_mass<ptab->index_cut; index_mass++) {

    wm = ptab->weight[index_mass]*ptab->m[index_mass]/ptab->rho_bar;

    term_at_k[whm_term_halo]          += wm*ptab->f_h[index_mass]*pwin->w_h2[index_mass];
    term_at_k[whm_term_halo_comp]     += wm*ptab->f_h[index_mass]*pwin->w_f2[index_mass];
    term_at_k[whm_term_filament]      += wm*ptab->f_f[index_mass]*pwin->w_f2[index_mass];
    term_at_k[whm_term_filament_comp] += wm*ptab->f_f[index_mass]*pwin->w_s2[index_mass];
    term_at_k[whm_term_sheet]         += wm*ptab->f_s[index_mass]*pwin->w_s2[index_mass];
    term_at_k[whm_term_sheet_comp]    += wm*ptab->f_s[index_mass]*pwin->w_s2[index_mass]*pwin->w_t2_rnl;
  }

  /** - completion with the mass outside the table, as objects of the lowest mass */

  wm = ptab->m[0]/ptab->rho_bar;

  term_at_k[whm_term_halo]          += wm*(1.-ptab->S_h)*pwin->w_h2[0];
  term_at_k[whm_term_halo_comp]     += wm*(1.-ptab->S_h)*pwin->w_f2_completion;
  term_at_k[whm_term_filament]      += wm*(1.-ptab->S_f)*pwin->w_f2_completion;
  term_at_k[whm_term_filament_comp] += wm*(1.-ptab->S_f)*pwin->w_s2_completion;
  term_at_k[whm_term_sheet]         += wm*(1.-ptab->S_s)*pwin->w_s2_completion;
  term_at_k[whm_term_sheet_comp]    += wm*(1.-ptab->S_s)*pwin->w_t2[0];

  return _SUCCESS_;
}
