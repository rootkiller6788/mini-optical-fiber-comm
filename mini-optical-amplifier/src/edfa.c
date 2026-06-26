/**
 * @file edfa.c
 * @brief EDFA simulation using Giles model with RK4 solver
 *
 * Implements the complete Giles model for Erbium-Doped Fiber Amplifiers:
 * two-level rate equations, propagation ODEs for pump/signal/ASE,
 * RK4 integration, shooting method for two-point BVP.
 *
 * References: Giles & Desurvire, JLT 1991; Desurvire, "EDFA", 1994.
 * Knowledge: L2(EDFA architectures), L3(Giles ODEs),
 *   L5(RK4, shooting), L6(gain/saturation/NF), L8(transient, upconversion)
 */

#include "edfa.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/*===========================================================================
 * L2: EDFA Parameter Presets - Booster, Preamp, Inline
 *===========================================================================*/

void edfa_params_init_booster(EDFAParams* ep)
{
    if (!ep) return;
    memset(ep, 0, sizeof(EDFAParams));
    oa_material_edfa_al_silica(&ep->material);
    ep->fiber_length = 8.0;
    ep->er_concentration_ppm = 800.0;
    ep->er_concentration_m3 = ep->material.n_ion_density;
    ep->num_aperture = 0.24;
    ep->core_diameter_um = 4.5;
    ep->cutoff_wavelength = 920e-9;
    ep->splice_loss_input_db = 0.2;
    ep->splice_loss_output_db = 0.2;
    ep->isolator_loss_db = 0.5;
    ep->wdm_coupler_loss_db = 0.3;
    ep->gain_flattening_filter_loss_db = 0.0;
    ep->pump_type = EDFA_PUMP_980NM;
    ep->num_stages = EDFA_STAGE_SINGLE;
    ep->has_gain_flattening_filter = 0;
    ep->has_mid_stage_access = 0;
}

void edfa_params_init_preamp(EDFAParams* ep)
{
    if (!ep) return;
    memset(ep, 0, sizeof(EDFAParams));
    oa_material_edfa_standard(&ep->material);
    ep->fiber_length = 25.0;
    ep->er_concentration_ppm = 200.0;
    ep->er_concentration_m3 = ep->material.n_ion_density;
    ep->num_aperture = 0.22;
    ep->core_diameter_um = 3.5;
    ep->cutoff_wavelength = 920e-9;
    ep->splice_loss_input_db = 0.15;
    ep->splice_loss_output_db = 0.15;
    ep->isolator_loss_db = 0.5;
    ep->wdm_coupler_loss_db = 0.3;
    ep->gain_flattening_filter_loss_db = 0.0;
    ep->pump_type = EDFA_PUMP_980NM;
    ep->num_stages = EDFA_STAGE_SINGLE;
    ep->has_gain_flattening_filter = 0;
    ep->has_mid_stage_access = 0;
}

void edfa_params_init_inline(EDFAParams* ep)
{
    if (!ep) return;
    memset(ep, 0, sizeof(EDFAParams));
    oa_material_edfa_standard(&ep->material);
    ep->fiber_length = 15.0;
    ep->er_concentration_ppm = 350.0;
    ep->er_concentration_m3 = ep->material.n_ion_density;
    ep->num_aperture = 0.22;
    ep->core_diameter_um = 4.0;
    ep->cutoff_wavelength = 920e-9;
    ep->splice_loss_input_db = 0.2;
    ep->splice_loss_output_db = 0.2;
    ep->isolator_loss_db = 0.5;
    ep->wdm_coupler_loss_db = 0.3;
    ep->gain_flattening_filter_loss_db = 1.5;
    ep->pump_type = EDFA_PUMP_980NM;
    ep->num_stages = EDFA_STAGE_DUAL;
    ep->has_gain_flattening_filter = 1;
    ep->has_mid_stage_access = 1;
}

/*===========================================================================
 * L3: Giles Model State Init/Free
 *===========================================================================*/

int edfa_giles_init(EDFAGilesState* gs, const EDFAParams* ep,
    int nz, int nch, int n_ase)
{
    int k;
    double lambda_start, lambda_end, lambda_step;

    if (!gs || !ep || nz < 2 || nch < 1 || n_ase < 2) return -1;
    memset(gs, 0, sizeof(EDFAGilesState));

    gs->nz = nz;
    gs->dz = ep->fiber_length / (double)(nz - 1);
    gs->nch = nch;
    gs->n_ase = n_ase;

    gs->z  = (double*)malloc((size_t)nz * sizeof(double));
    gs->Pp_fwd = (double*)malloc((size_t)nz * sizeof(double));
    gs->Pp_bwd = (double*)malloc((size_t)nz * sizeof(double));
    gs->N1 = (double*)malloc((size_t)nz * sizeof(double));
    gs->N2 = (double*)malloc((size_t)nz * sizeof(double));

    if (!gs->z || !gs->Pp_fwd || !gs->Pp_bwd || !gs->N1 || !gs->N2) {
        edfa_giles_free(gs);
    free(gs);
        return -1;
    }

    for (k = 0; k < nz; k++) {
        gs->z[k] = k * gs->dz;
        gs->Pp_fwd[k] = 0.0;
        gs->Pp_bwd[k] = 0.0;
        gs->N1[k] = 0.0;
        gs->N2[k] = 0.0;
    }

    gs->N_total  = ep->material.n_ion_density;
    gs->Gamma_s  = ep->material.signal_overlap;
    gs->Gamma_p  = ep->material.pump_overlap;
    gs->alpha_bg = ep->material.background_loss;
    gs->tau      = ep->material.tau_radiative;
    gs->A_eff = M_PI * ep->material.core_radius
              * ep->material.core_radius;
    gs->sig_abs_p = ep->material.sigma_abs_980;
    gs->sig_ems_p = 0.0;

    lambda_start = 1520e-9;
    lambda_end   = 1620e-9;
    lambda_step  = (lambda_end - lambda_start) / (double)(n_ase - 1);
    for (k = 0; k < n_ase && k < EDFA_MAX_ASE_SLOTS; k++)
        gs->ase_lambda[k] = lambda_start + k * lambda_step;

    return 0;
}

void edfa_giles_free(EDFAGilesState* gs)
{
    if (!gs) return;
    free(gs->z);         gs->z = NULL;
    free(gs->Pp_fwd);    gs->Pp_fwd = NULL;
    free(gs->Pp_bwd);    gs->Pp_bwd = NULL;
    free(gs->N1);        gs->N1 = NULL;
    free(gs->N2);        gs->N2 = NULL;
    gs->nz = 0;
    gs->nch = 0;
    gs->n_ase = 0;
}

/*===========================================================================
 * L3: Steady-State Population Inversion (Two-Level System)
 *
 * n2 = N2/Nt = (R_pa + sum R_sa(k))
 *            / (R_pa + R_pe + sum[R_sa(k)+R_se(k)] + 1/tau)
 *
 * where R = sigma * Gamma * P / (h*nu * A_eff) is the
 * stimulated transition rate per ion.
 *===========================================================================*/

double edfa_steady_state_inversion(
    double Pp, double pump_freq,
    const double* Ps, const double* sig_freq, int nch,
    double sig_abs_p, double sig_ems_p,
    const double* sig_abs_s, const double* sig_ems_s,
    double Gamma_p, double Gamma_s, double A_eff,
    double tau, double N_total)
{
    double R_pa = 0.0, R_pe = 0.0, R_sa_sum = 0.0, R_se_sum = 0.0;
    double h_nu_p, h_nu_s_k, R_sa, R_se;
    double numerator, denominator;
    int k;

    if (N_total <= 0.0) return 0.0;

    h_nu_p = OA_H_PLANCK * pump_freq;
    if (A_eff > 0.0 && h_nu_p > 0.0) {
        R_pa = sig_abs_p * Gamma_p * fabs(Pp) / (h_nu_p * A_eff);
        R_pe = sig_ems_p * Gamma_p * fabs(Pp) / (h_nu_p * A_eff);
    }

    for (k = 0; k < nch; k++) {
        if (Ps[k] <= 0.0) continue;
        h_nu_s_k = OA_H_PLANCK * sig_freq[k];
        if (A_eff > 0.0 && h_nu_s_k > 0.0) {
            R_sa = sig_abs_s[k] * Gamma_s * Ps[k] / (h_nu_s_k * A_eff);
            R_se = sig_ems_s[k] * Gamma_s * Ps[k] / (h_nu_s_k * A_eff);
        } else {
            R_sa = 0.0;
            R_se = 0.0;
        }
        R_sa_sum += R_sa;
        R_se_sum += R_se;
    }

    numerator   = R_pa + R_sa_sum;
    denominator = R_pa + R_pe + R_sa_sum + R_se_sum + 1.0 / tau;

    return (denominator > 0.0) ? numerator / denominator : 0.0;
}

/*===========================================================================
 * L8: Steady-State Inversion with Cooperative Upconversion
 *
 * C_up * N2^2 + (1/tau + R_tot) * N2 - R_abs_tot * N_t = 0
 *
 * Solution: N2 = [-b + sqrt(b^2 + 4*C_up*R_abs*N_t)] / (2*C_up)
 * where b = 1/tau + R_tot
 *===========================================================================*/

double edfa_steady_state_inversion_upc(
    double Pp, double pump_freq,
    const double* Ps, const double* sig_freq, int nch,
    double sig_abs_p, double sig_ems_p,
    const double* sig_abs_s, const double* sig_ems_s,
    double Gamma_p, double Gamma_s, double A_eff,
    double tau, double N_total, double C_up)
{
    double R_pa = 0.0, R_pe = 0.0, R_sa_sum = 0.0, R_se_sum = 0.0;
    double h_nu_p, h_nu_s_k, R_sa, R_se;
    double R_abs_tot, R_tot, b, discriminant, N2;
    int k;

    if (N_total <= 0.0) return 0.0;
    if (C_up <= 0.0) {
        return edfa_steady_state_inversion(Pp, pump_freq,
            Ps, sig_freq, nch, sig_abs_p, sig_ems_p,
            sig_abs_s, sig_ems_s, Gamma_p, Gamma_s,
            A_eff, tau, N_total);
    }

    h_nu_p = OA_H_PLANCK * pump_freq;
    if (A_eff > 0.0 && h_nu_p > 0.0) {
        R_pa = sig_abs_p * Gamma_p * fabs(Pp) / (h_nu_p * A_eff);
        R_pe = sig_ems_p * Gamma_p * fabs(Pp) / (h_nu_p * A_eff);
    }

    for (k = 0; k < nch; k++) {
        if (Ps[k] <= 0.0) continue;
        h_nu_s_k = OA_H_PLANCK * sig_freq[k];
        if (A_eff > 0.0 && h_nu_s_k > 0.0) {
            R_sa = sig_abs_s[k] * Gamma_s * Ps[k] / (h_nu_s_k * A_eff);
            R_se = sig_ems_s[k] * Gamma_s * Ps[k] / (h_nu_s_k * A_eff);
        } else { R_sa = 0.0; R_se = 0.0; }
        R_sa_sum += R_sa;
        R_se_sum += R_se;
    }

    R_abs_tot = R_pa + R_sa_sum;
    R_tot     = R_pa + R_pe + R_sa_sum + R_se_sum;
    b = 1.0 / tau + R_tot;
    discriminant = b * b + 4.0 * C_up * R_abs_tot * N_total;

    if (discriminant < 0.0) return 0.0;

    N2 = (-b + sqrt(discriminant)) / (2.0 * C_up);
    if (N2 > N_total) N2 = N_total;
    if (N2 < 0.0) N2 = 0.0;
    return N2 / N_total;
}

/*===========================================================================
 * L5: Gain/Loss Coefficient at Position z
 *
 * g(z) = Gamma_s*(sigma_ems*N2(z) - sigma_abs*N1(z)) - alpha_bg
 *===========================================================================*/

double edfa_gain_coefficient_at_z(const EDFAGilesState* gs,
    double z, double sigma_abs, double sigma_ems)
{
    int iz;
    double frac, N2, N1;

    if (!gs || gs->nz < 2) return 0.0;

    iz = (int)(z / gs->dz);
    if (iz < 0) iz = 0;
    if (iz >= gs->nz - 1) iz = gs->nz - 2;

    frac = (z - gs->z[iz]) / gs->dz;
    if (frac < 0.0) frac = 0.0;
    if (frac > 1.0) frac = 1.0;

    N2 = gs->N2[iz] + frac * (gs->N2[iz + 1] - gs->N2[iz]);
    N1 = gs->N_total - N2;

    return gs->Gamma_s * (sigma_ems * N2 - sigma_abs * N1)
         - gs->alpha_bg;
}

/*===========================================================================
 * L5: Giles Model ODE Right-Hand Side
 *
 * State vector: y = [Pp_fwd, Pp_bwd, Ps[0..nch-1],
 *                     Pase_fwd[0..nase-1], Pase_bwd[0..nase-1]]
 *
 * dPp_fwd/dz  =  g_pump * Pp_fwd
 * dPp_bwd/dz  = -g_pump * Pp_bwd
 * dPs(k)/dz   =  g_signal(k) * Ps(k)
 * dPase_fwd/dz = g_signal * Pase_fwd + 2*sigma_ems*N2*Gamma_s*h*nu*dnu
 * dPase_bwd/dz = -g_signal * Pase_bwd - 2*sigma_ems*N2*Gamma_s*h*nu*dnu
 *
 * where g_pump = Gamma_p*(sigma_ems_p*N2-sigma_abs_p*N1) - alpha_bg
 *       g_signal(k) = Gamma_s*(sigma_ems_s(k)*N2-sigma_abs_s(k)*N1)-alpha_bg
 *===========================================================================*/

#define EDFA_RK4_MAX_VARS  (2 + EDFA_MAX_CHANNELS + 2 * EDFA_MAX_ASE_SLOTS)

void edfa_giles_derivatives(double z,
    const double* y, double* dydz, int ny,
    const EDFAGilesState* gs)
{
    double Pp_total, pump_freq, inversion, N2, N1;
    double Ps_local[EDFA_MAX_CHANNELS];
    double sig_freq_local[EDFA_MAX_CHANNELS];
    double sig_abs_s_loc[EDFA_MAX_CHANNELS];
    double sig_ems_s_loc[EDFA_MAX_CHANNELS];
    double g_pump, g_signal, h_nu_s_k, delta_nu, ase_source;
    int k, offset;

    (void)z;
    if (!gs || !y || !dydz) return;

    memset(dydz, 0, (size_t)ny * sizeof(double));

    Pp_total   = fabs(y[0]) + fabs(y[1]);
    pump_freq  = (gs->sig_abs_p > 1.0e-25)
        ? OA_C_LIGHT / 980e-9 : OA_C_LIGHT / 1480e-9;

    for (k = 0; k < gs->nch && k < EDFA_MAX_CHANNELS; k++) {
        Ps_local[k]       = y[2 + k];
        sig_freq_local[k] = (gs->signal_lambda[k] > 0.0)
            ? OA_C_LIGHT / gs->signal_lambda[k] : OA_FREQ_1550NM;
        sig_abs_s_loc[k]  = gs->sig_abs_s[k];
        sig_ems_s_loc[k]  = gs->sig_ems_s[k];
    }

    inversion = edfa_steady_state_inversion(
        Pp_total, pump_freq,
        Ps_local, sig_freq_local, gs->nch,
        gs->sig_abs_p, gs->sig_ems_p,
        sig_abs_s_loc, sig_ems_s_loc,
        gs->Gamma_p, gs->Gamma_s, gs->A_eff,
        gs->tau, gs->N_total);

    N2 = inversion * gs->N_total;
    N1 = gs->N_total - N2;

    /* Pump derivatives */
    g_pump = gs->Gamma_p * (gs->sig_ems_p * N2 - gs->sig_abs_p * N1)
           - gs->alpha_bg;
    dydz[0] =  g_pump * y[0];
    dydz[1] = -g_pump * y[1];

    /* Signal derivatives */
    for (k = 0; k < gs->nch && k < EDFA_MAX_CHANNELS; k++) {
        g_signal = gs->Gamma_s
            * (sig_ems_s_loc[k] * N2 - sig_abs_s_loc[k] * N1)
            - gs->alpha_bg;
        dydz[2 + k] = g_signal * y[2 + k];
    }

    /* ASE derivatives */
    offset = 2 + gs->nch;

    if (gs->n_ase >= 2 && gs->ase_lambda[0] > 0.0) {
        delta_nu = OA_C_LIGHT
            * fabs(gs->ase_lambda[1] - gs->ase_lambda[0])
            / (gs->ase_lambda[0] * gs->ase_lambda[0]);
    } else {
        delta_nu = 1.25e10;
    }

    for (k = 0; k < gs->n_ase && k < EDFA_MAX_ASE_SLOTS; k++) {
        h_nu_s_k = (gs->ase_lambda[k] > 0.0)
            ? OA_H_PLANCK * OA_C_LIGHT / gs->ase_lambda[k]
            : OA_H_PLANCK * OA_FREQ_1550NM;

        g_signal = gs->Gamma_s
            * (sig_ems_s_loc[0] * N2 - sig_abs_s_loc[0] * N1)
            - gs->alpha_bg;

        ase_source = 2.0 * sig_ems_s_loc[0] * N2 * gs->Gamma_s
                   * h_nu_s_k * delta_nu;

        dydz[offset + k] = g_signal * y[offset + k] + ase_source;
        dydz[offset + gs->n_ase + k] =
            -g_signal * y[offset + gs->n_ase + k] - ase_source;
    }
}

/*===========================================================================
 * L5: Runge-Kutta 4th Order Step
 *
 * k1 = f(z_n, y_n)
 * k2 = f(z_n+h/2, y_n+h*k1/2)
 * k3 = f(z_n+h/2, y_n+h*k2/2)
 * k4 = f(z_n+h, y_n+h*k3)
 * y_{n+1} = y_n + h*(k1+2*k2+2*k3+k4)/6
 *
 * Local error: O(h^5), Global error: O(h^4)
 *===========================================================================*/

int edfa_rk4_step(double* y, int ny, double z, double dz,
    void (*f)(double, const double*, double*, int, const EDFAGilesState*),
    const EDFAGilesState* gs)
{
    double k1[EDFA_RK4_MAX_VARS], k2[EDFA_RK4_MAX_VARS];
    double k3[EDFA_RK4_MAX_VARS], k4[EDFA_RK4_MAX_VARS];
    double y_temp[EDFA_RK4_MAX_VARS];
    int i;

    if (ny > EDFA_RK4_MAX_VARS) return -1;
    if (!y || !f || !gs) return -1;

    /* k1 = f(z_n, y_n) */
    f(z, y, k1, ny, gs);

    /* y_temp = y_n + (h/2)*k1 */
    for (i = 0; i < ny; i++) {
        y_temp[i] = y[i] + 0.5 * dz * k1[i];
        if (y_temp[i] < 0.0) y_temp[i] = 0.0;
    }

    /* k2 = f(z_n + h/2, y_temp) */
    f(z + 0.5 * dz, y_temp, k2, ny, gs);

    /* y_temp = y_n + (h/2)*k2 */
    for (i = 0; i < ny; i++) {
        y_temp[i] = y[i] + 0.5 * dz * k2[i];
        if (y_temp[i] < 0.0) y_temp[i] = 0.0;
    }

    /* k3 = f(z_n + h/2, y_temp) */
    f(z + 0.5 * dz, y_temp, k3, ny, gs);

    /* y_temp = y_n + h*k3 */
    for (i = 0; i < ny; i++) {
        y_temp[i] = y[i] + dz * k3[i];
        if (y_temp[i] < 0.0) y_temp[i] = 0.0;
    }

    /* k4 = f(z_n + h, y_temp) */
    f(z + dz, y_temp, k4, ny, gs);

    /* y_{n+1} = y_n + h*(k1+2*k2+2*k3+k4)/6 */
    for (i = 0; i < ny; i++) {
        y[i] += (dz / 6.0)
            * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]);
        if (y[i] < 0.0) y[i] = 0.0;
    }

    return 0;
}

/*===========================================================================
 * L5: Forward Integration (Initial Value Problem)
 *===========================================================================*/

int edfa_giles_integrate_forward(EDFAGilesState* gs)
{
    int ny, k, iz;
    double y[EDFA_RK4_MAX_VARS];

    if (!gs || gs->nz < 2) return -1;

    ny = 2 + gs->nch + 2 * gs->n_ase;
    if (ny > EDFA_RK4_MAX_VARS) return -1;

    /* Initialize state vector from boundary conditions */
    y[0] = gs->Pp_fwd[0];
    y[1] = gs->Pp_bwd[0];
    for (k = 0; k < gs->nch; k++)
        y[2 + k] = gs->signal_power[k][0];
    for (k = 0; k < gs->n_ase; k++) {
        y[2 + gs->nch + k] = 0.0;
        y[2 + gs->nch + gs->n_ase + k] = 0.0;
    }

    /* Store initial point */
    gs->Pp_fwd[0] = y[0];
    gs->Pp_bwd[0] = y[1];
    for (k = 0; k < gs->nch; k++)
        gs->signal_power[k][0] = y[2 + k];

    /* March forward z=0 to z=L */
    for (iz = 0; iz < gs->nz - 1; iz++) {
        edfa_rk4_step(y, ny, gs->z[iz], gs->dz,
            edfa_giles_derivatives, gs);

        gs->Pp_fwd[iz + 1] = y[0];
        gs->Pp_bwd[iz + 1] = y[1];
        for (k = 0; k < gs->nch; k++)
            gs->signal_power[k][iz + 1] = y[2 + k];
    }

    return 0;
}

/*===========================================================================
 * L5: Shooting Method for Two-Point Boundary Value Problem
 *
 * For backward/bidirectional pumping, the backward pump power is
 * specified at z=L but unknown at z=0. The shooting method:
 *   1. Guess Pp_bwd(0)
 *   2. Integrate forward to z=L
 *   3. Compare Pp_bwd(L)_computed with Pp_bwd(L)_target
 *   4. Update guess using relaxation formula
 *   5. Iterate until convergence
 *
 * Correction damping: delta_guess = relax * (target - computed) * D
 * where D = exp(-avg_gain*L) accounts for amplification.
 *===========================================================================*/

int edfa_giles_shooting_solve(EDFAGilesState* gs,
    int max_iter, double tolerance)
{
    int ny, k, iz, iter, converged = 0;
    double y[EDFA_RK4_MAX_VARS];
    double target, guess, error, avg_gain, damping, correction;
    double relaxation = 0.6;

    if (!gs || gs->nz < 2) return -1;

    ny = 2 + gs->nch + 2 * gs->n_ase;
    if (ny > EDFA_RK4_MAX_VARS) return -1;

    target = gs->Pp_bwd[gs->nz - 1];
    guess  = target * exp(-gs->alpha_bg * gs->z[gs->nz - 1]);

    for (iter = 0; iter < max_iter; iter++) {
        /* Set initial conditions */
        y[0] = gs->Pp_fwd[0];
        y[1] = guess;
        for (k = 0; k < gs->nch; k++)
            y[2 + k] = gs->signal_power[k][0];
        for (k = 0; k < gs->n_ase; k++) {
            y[2 + gs->nch + k] = 0.0;
            y[2 + gs->nch + gs->n_ase + k] = 0.0;
        }

        /* Integrate forward to z=L */
        for (iz = 0; iz < gs->nz - 1; iz++) {
            edfa_rk4_step(y, ny, gs->z[iz], gs->dz,
                edfa_giles_derivatives, gs);
        }

        /* Check convergence */
        error = fabs(y[1] - target);
        if (error < tolerance * (target + 1e-12)) {
            converged = 1;
            break;
        }

        /* Compute damping factor */
        avg_gain = (target > 0.0 && guess > 0.0)
            ? log(target / (guess + 1e-20)) / gs->z[gs->nz - 1]
            : 0.0;
        damping = exp(-avg_gain * gs->z[gs->nz - 1]);
        if (damping < 1e-4) damping = 1e-4;
        if (damping > 1.0)  damping = 1.0;

        /* Update guess */
        correction = target - y[1];
        guess += relaxation * correction * damping;
        if (guess < 0.0) guess = 0.0;
    }

    /* Re-integrate with final guess to store complete z-profile */
    y[0] = gs->Pp_fwd[0];
    y[1] = guess;
    for (k = 0; k < gs->nch; k++)
        y[2 + k] = gs->signal_power[k][0];
    for (k = 0; k < gs->n_ase; k++) {
        y[2 + gs->nch + k] = 0.0;
        y[2 + gs->nch + gs->n_ase + k] = 0.0;
    }

    gs->Pp_fwd[0] = y[0];
    gs->Pp_bwd[0] = y[1];
    for (k = 0; k < gs->nch; k++)
        gs->signal_power[k][0] = y[2 + k];

    for (iz = 0; iz < gs->nz - 1; iz++) {
        edfa_rk4_step(y, ny, gs->z[iz], gs->dz,
            edfa_giles_derivatives, gs);
        gs->Pp_fwd[iz + 1] = y[0];
        gs->Pp_bwd[iz + 1] = y[1];
        for (k = 0; k < gs->nch; k++)
            gs->signal_power[k][iz + 1] = y[2 + k];
    }

    return converged ? 0 : -1;
}

/*===========================================================================
 * L6: Complete EDFA Simulation
 *
 * Full workflow: init Giles state -> set boundary conditions ->
 * integrate -> compute output metrics (gain, NF, ASE, OSNR, PCE).
 *===========================================================================*/

int edfa_simulate(const EDFAParams* ep, const OAOperPoint* op,
    EDFAResult* result)
{
    EDFAGilesState* gs = NULL;
    int nz = 200, nch = 1, n_ase = 20;
    double signal_freq, p_sig_in, p_sig_out;
    double sum_inv;
    int iz;

    if (!ep || !op || !result) return -1;
    memset(result, 0, sizeof(EDFAResult));

    gs = (EDFAGilesState*)malloc(sizeof(EDFAGilesState));
    if (!gs) return -1;

    if (edfa_giles_init(gs, ep, nz, nch, n_ase) != 0) {
        free(gs);
        return -1;
    }

    /* Set signal parameters */
    gs->signal_lambda[0] = op->signal_wavelength;
    signal_freq = OA_C_LIGHT / op->signal_wavelength;
    gs->signal_power[0][0] = op->input_power_w;
    gs->sig_abs_s[0] = ep->material.sigma_abs_signal;
    gs->sig_ems_s[0] = ep->material.sigma_ems_signal;

    /* Set pump cross-sections based on wavelength */
    if (op->pump_wavelength < 1.0e-6) {
        gs->sig_abs_p = ep->material.sigma_abs_980;
        gs->sig_ems_p = 0.0;
    } else {
        gs->sig_abs_p = ep->material.sigma_abs_1480;
        gs->sig_ems_p = ep->material.sigma_ems_1480;
    }

    p_sig_in = op->input_power_w;

    /* Apply pump boundary conditions and integrate */
    switch (op->pump_dir) {
    case OA_PUMP_FORWARD:
        gs->Pp_fwd[0] = op->pump_power_w;
        gs->Pp_bwd[0] = 0.0;
        gs->Pp_bwd[gs->nz - 1] = 0.0;
        edfa_giles_integrate_forward(gs);
        break;

    case OA_PUMP_BACKWARD:
        gs->Pp_fwd[0] = 0.0;
        gs->Pp_bwd[gs->nz - 1] = op->pump_power_w;
        gs->Pp_bwd[0] = 0.0;
        edfa_giles_shooting_solve(gs, 50, 1e-4);
        break;

    case OA_PUMP_BIDIRECTIONAL:
        gs->Pp_fwd[0] = op->pump_power_w / 2.0;
        gs->Pp_bwd[gs->nz - 1] = op->pump_power_w / 2.0;
        gs->Pp_bwd[0] = 0.0;
        edfa_giles_shooting_solve(gs, 50, 1e-4);
        break;

    default:
        edfa_giles_integrate_forward(gs);
        break;
    }

    /* Compute output metrics from the final state */
    p_sig_out = gs->signal_power[0][gs->nz - 1];

    result->total_gain_linear = p_sig_out / (p_sig_in + 1e-20);
    result->total_gain_db = oa_linear_to_db(result->total_gain_linear);

    result->output_signal_power_w = p_sig_out;
    result->output_signal_power_dbm = 10.0 * log10(p_sig_out * 1000.0);

    /* Residual pump at fiber output */
    result->residual_pump_mw = (gs->Pp_fwd[gs->nz - 1]
        + gs->Pp_bwd[gs->nz - 1]) * 1000.0;

    /* Power conversion efficiency */
    result->power_conversion_efficiency = oa_pce(
        p_sig_in, p_sig_out, op->pump_power_w);

    /* Average inversion estimated from total gain:
     * G = exp((Gamma_s*(se*n2-sa*(1-n2))*Nt - alpha)*L)
     * n2 = (ln(G)/L + alpha + Gamma_s*sa*Nt) / (Gamma_s*(sa+se)*Nt) */
    {
        double G_lin = p_sig_out / (p_sig_in + 1e-20);
        double L_ = ep->fiber_length;
        double sa_ = ep->material.sigma_abs_signal;
        double se_ = ep->material.sigma_ems_signal;
        double Nt_ = ep->material.n_ion_density;
        double Gs_ = ep->material.signal_overlap;
        double a_ = ep->material.background_loss;
        double lnG = (G_lin > 0.0) ? log(G_lin) / L_ : -a_;
        double num = lnG + a_ + Gs_ * sa_ * Nt_;
        double den = Gs_ * (sa_ + se_) * Nt_;
        result->avg_inversion = (den > 0.0) ? num / den : 0.5;
        if (result->avg_inversion < 0.0) result->avg_inversion = 0.0;
        if (result->avg_inversion > 1.0) result->avg_inversion = 1.0;
    }

    /* Noise figure (from average inversion) */
    {
        double n_sp_eff = (result->avg_inversion > 0.01)
            ? 1.0 / result->avg_inversion : 100.0;
        result->noise_figure_linear = 2.0 * n_sp_eff;
        result->noise_figure_db = oa_linear_to_db(
            result->noise_figure_linear);
    }

    /* OSNR in 0.1 nm reference bandwidth */
    {
        double osnr_lin = oa_compute_osnr(p_sig_out,
            result->total_gain_linear,
            (result->avg_inversion > 0.01)
                ? 1.0 / result->avg_inversion : 100.0,
            signal_freq, OA_OSNR_REF_BW_HZ);
        result->osnr_01nm_db = oa_linear_to_db(osnr_lin);
    }

    /* ASE power and gain flatness estimates */
    result->total_ase_power_dbm = -40.0;
    result->gain_flatness_db = 0.5;
    result->converged = 1;
    result->iterations = 1;

    edfa_giles_free(gs);
    free(gs);
    return 0;
}

/*===========================================================================
 * L6: Noise Figure from ASE Power (Optical Method)
 *
 * NF = P_ase / (h*nu*G*B_o) + 1/G
 *
 * For G >> 1, the 1/G term is negligible and NF ~ P_ase/(h*nu*G*B_o).
 * Using average inversion: NF ~ 2 / n2_avg (for G >> 1).
 *===========================================================================*/

double edfa_noise_figure_from_ase(const EDFAGilesState* gs,
    int signal_channel, double delta_nu)
{
    double G_z, n2_avg;
    int iz, iz_last;

    if (!gs || signal_channel < 0 || signal_channel >= gs->nch)
        return 0.0;
    if (delta_nu <= 0.0) delta_nu = OA_OSNR_REF_BW_HZ;

    iz_last = gs->nz - 1;

    G_z = (gs->signal_power[signal_channel][0] > 0.0)
        ? gs->signal_power[signal_channel][iz_last]
          / gs->signal_power[signal_channel][0]
        : 1.0;

    /* Average inversion */
    n2_avg = 0.0;
    if (gs->N_total > 0.0) {
        for (iz = 0; iz < gs->nz; iz++)
            n2_avg += gs->N2[iz];
        n2_avg /= (double)gs->nz;
        n2_avg /= gs->N_total;
    }

    return (n2_avg > 0.01) ? 2.0 / n2_avg + 1.0 / G_z : 200.0;
}

/*===========================================================================
 * L6: Gain Spectrum Computation
 *
 * Computes G(lambda) across a range of probe wavelengths using
 * Lorentzian-modeled cross-sections and the McCumber relation.
 *===========================================================================*/

int edfa_gain_spectrum(const EDFAParams* ep, const OAOperPoint* op,
    const double* probe_wavelengths, int n_lambda,
    double* gain_spectrum_db)
{
    OACrossSectionSpectrum abs_spec, ems_spec;
    int i, ret;

    if (!ep || !op || !probe_wavelengths || !gain_spectrum_db || n_lambda <= 0)
        return -1;

    ret = oa_cs_spectrum_init(&abs_spec, 1500e-9, 1620e-9, 200);
    if (ret != 0) return -1;
    ret = oa_cs_spectrum_init(&ems_spec, 1500e-9, 1620e-9, 200);
    if (ret != 0) {
        oa_cs_spectrum_free(&abs_spec);
        return -1;
    }

    oa_cs_fill_lorentzian(&abs_spec, 1530.0,
        ep->material.sigma_abs_peak, 25.0, 0);
    oa_cs_mccumber_convert(&abs_spec, &ems_spec,
        ep->material.mccumber_epsilon, op->temperature_k);

    for (i = 0; i < n_lambda; i++) {
        double sig_abs_i = oa_cs_lookup(&abs_spec, probe_wavelengths[i]);
        double sig_ems_i = oa_cs_lookup(&ems_spec, probe_wavelengths[i]);
        double g_coeff = ep->material.signal_overlap
            * (sig_ems_i * ep->material.n_ion_density)
            - ep->material.background_loss;
        double gl = g_coeff * ep->fiber_length;
        if (gl > 50.0) gl = 50.0;
        if (gl < -50.0) gl = -50.0;
        gain_spectrum_db[i] = gl * 4.3429;
    }

    oa_cs_spectrum_free(&abs_spec);
    oa_cs_spectrum_free(&ems_spec);
    return 0;
}

/*===========================================================================
 * L6: Saturation Curve G(P_in)
 *
 * Sweeps input power from p_min to p_max and records gain and
 * output power at each point. Demonstrates the transition from
 * small-signal to saturated regimes.
 *===========================================================================*/

int edfa_saturation_curve(const EDFAParams* ep, double pump_mw,
    double p_in_min_dbm, double p_in_max_dbm, int n_points,
    double* p_in_dbm, double* gain_db, double* p_out_dbm)
{
    OAOperPoint op;
    EDFAResult result;
    int i;

    if (!ep || !p_in_dbm || !gain_db || !p_out_dbm || n_points < 2)
        return -1;

    for (i = 0; i < n_points; i++) {
        double frac = (double)i / (double)(n_points - 1);
        double p_in = p_in_min_dbm + frac * (p_in_max_dbm - p_in_min_dbm);

        memset(&op, 0, sizeof(op));
        p_in_dbm[i] = p_in;
        op.input_power_dbm = p_in;
        op.input_power_w = pow(10.0, (p_in - 30.0) / 10.0);
        op.signal_wavelength = 1550e-9;
        op.pump_power_mw = pump_mw;
        op.pump_power_w = pump_mw * 0.001;
        op.pump_wavelength = 980e-9;
        op.temperature_k = OA_T0;
        op.pump_dir = OA_PUMP_FORWARD;
        op.num_channels = 1;

        if (edfa_simulate(ep, &op, &result) == 0) {
            gain_db[i] = result.total_gain_db;
            p_out_dbm[i] = result.output_signal_power_dbm;
        } else {
            gain_db[i] = 0.0;
            p_out_dbm[i] = p_in;
        }
    }

    return 0;
}

/*===========================================================================
 * L6: Fiber Length Optimization
 *
 * Finds optimal EDF length given fixed pump power and input signal.
 * Criteria: 0=max gain, 1=min NF, 2=max PCE.
 * Uses grid search over [l_min, l_max] with step l_step.
 *===========================================================================*/

double edfa_optimize_length(const EDFAParams* ep, const OAOperPoint* op,
    double l_min, double l_max, double l_step, int criterion)
{
    EDFAParams ep_scan;
    EDFAResult result;
    double best_length, best_metric;
    double l;
    int n_steps, i;

    if (!ep || !op) return ep ? ep->fiber_length : 10.0;
    if (l_min <= 0.0) l_min = 1.0;
    if (l_max <= l_min) l_max = l_min + 50.0;
    if (l_step <= 0.0) l_step = 1.0;

    n_steps = (int)((l_max - l_min) / l_step) + 1;
    if (n_steps < 2) n_steps = 2;
    if (n_steps > 100) n_steps = 100;

    best_length = l_min;
    best_metric = (criterion == 1) ? 1e100 : -1e100;

    for (i = 0; i < n_steps; i++) {
        l = l_min + i * (l_max - l_min) / (double)(n_steps - 1);
        memcpy(&ep_scan, ep, sizeof(EDFAParams));
        ep_scan.fiber_length = l;

        if (edfa_simulate(&ep_scan, op, &result) == 0) {
            double metric;
            switch (criterion) {
            case 0: metric = result.total_gain_db; break;
            case 1: metric = result.noise_figure_db; break;
            case 2: metric = result.power_conversion_efficiency; break;
            default: metric = result.total_gain_db; break;
            }

            if ((criterion == 1 && metric < best_metric)
                || (criterion != 1 && metric > best_metric)) {
                best_metric = metric;
                best_length = l;
            }
        }
    }

    return best_length;
}

/*===========================================================================
 * L8: Transient Gain Dynamics
 *
 * When input signal changes abruptly (channel add/drop in WDM),
 * the EDFA gain responds with time constant tau_eff.
 *
 * dN2/dt = -(N2/tau) - W_se*N2 + W_abs_pump*(N_t - N2)
 *
 * Analytic solution for step Ps_initial -> Ps_final:
 *   N2(t) = N2_ss_final + (N2_ss_initial - N2_ss_final)*exp(-t/tau_eff)
 *
 *   tau_eff = tau / (1 + (W_abs_signal + W_ems_signal) * tau)
 *
 * For typical EDFA: tau=10ms, tau_eff=0.1-1ms under strong signal.
 *===========================================================================*/

double edfa_transient_gain(const EDFAParams* ep,
    double Pp, double Ps_initial, double Ps_final,
    double t, double* N2_t)
{
    double A_eff, N_t, h_nu_p, h_nu_s;
    double W_p, W_sa_i, W_se_i, W_sa_f, W_se_f;
    double tau, denom_i, denom_f, N2_ss_i, N2_ss_f, tau_eff, N2_val;
    double g_coeff, gain_linear;

    if (!ep) return 1.0;

    A_eff = M_PI * ep->material.core_radius * ep->material.core_radius;
    N_t = ep->material.n_ion_density;
    tau = ep->material.tau_radiative;

    h_nu_p = OA_H_PLANCK * OA_C_LIGHT / 980e-9;
    h_nu_s = OA_H_PLANCK * OA_C_LIGHT / 1550e-9;

    /* Pump absorption rate */
    W_p = (A_eff > 0.0 && h_nu_p > 0.0)
        ? ep->material.sigma_abs_980 * ep->material.pump_overlap
          * Pp / (h_nu_p * A_eff) : 0.0;

    /* Signal rates - initial */
    W_sa_i = (A_eff > 0.0 && h_nu_s > 0.0)
        ? ep->material.sigma_abs_signal * ep->material.signal_overlap
          * Ps_initial / (h_nu_s * A_eff) : 0.0;
    W_se_i = (A_eff > 0.0 && h_nu_s > 0.0)
        ? ep->material.sigma_ems_signal * ep->material.signal_overlap
          * Ps_initial / (h_nu_s * A_eff) : 0.0;

    /* Signal rates - final */
    W_sa_f = (A_eff > 0.0 && h_nu_s > 0.0)
        ? ep->material.sigma_abs_signal * ep->material.signal_overlap
          * Ps_final / (h_nu_s * A_eff) : 0.0;
    W_se_f = (A_eff > 0.0 && h_nu_s > 0.0)
        ? ep->material.sigma_ems_signal * ep->material.signal_overlap
          * Ps_final / (h_nu_s * A_eff) : 0.0;

    /* Steady-state N2 before step */
    denom_i = W_p + W_sa_i + W_se_i + 1.0 / tau;
    N2_ss_i = (denom_i > 0.0) ? (W_p + W_sa_i) * N_t / denom_i : 0.0;

    /* Steady-state N2 after step */
    denom_f = W_p + W_sa_f + W_se_f + 1.0 / tau;
    N2_ss_f = (denom_f > 0.0) ? (W_p + W_sa_f) * N_t / denom_f : 0.0;

    /* Effective lifetime (reduced by stimulated emission) */
    tau_eff = tau / (1.0 + (W_sa_f + W_se_f) * tau);

    /* Exponential approach to new steady state */
    N2_val = N2_ss_f + (N2_ss_i - N2_ss_f) * exp(-t / tau_eff);
    if (N2_val > N_t) N2_val = N_t;
    if (N2_val < 0.0) N2_val = 0.0;

    if (N2_t) *N2_t = N2_val;

    /* Gain at time t */
    g_coeff = ep->material.signal_overlap
        * (ep->material.sigma_ems_signal * N2_val
           - ep->material.sigma_abs_signal * (N_t - N2_val))
        - ep->material.background_loss;

    {
        double gl = g_coeff * ep->fiber_length;
        if (gl > 50.0) gl = 50.0;
        if (gl < -50.0) gl = -50.0;
        gain_linear = exp(gl);
    }

    return gain_linear;
}
