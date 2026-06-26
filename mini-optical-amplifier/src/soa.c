/**
 * @file soa.c
 * @brief Semiconductor Optical Amplifier modeling
 * References: Agrawal & Dutta, "Semiconductor Lasers", 1993;
 *   Connelly, "Semiconductor Optical Amplifiers", 2002.
 * Knowledge: L1(SOA types), L2(carrier dynamics), L3(rate equations),
 *   L5(gain saturation, pattern effects), L6(XGM/XPM conversion),
 *   L8(FWM, chirp, nonlinearities)
 */

#include "soa.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

void soa_params_init_1550nm_tw(SOAParams* sp)
{
    if (!sp) return;
    memset(sp, 0, sizeof(SOAParams));
    sp->length = 1.5e-3;
    sp->width = 1.5e-6;
    sp->thickness = 0.2e-6;
    sp->confinement_factor = 0.35;
    sp->differential_gain = 2.5e-20;
    sp->transparency_carrier_density = 1.0e24;
    sp->nonlinear_gain_coeff = 1.0e-23;
    sp->carrier_lifetime = 0.3e-9;
    sp->bimolecular_recomb_coeff = 1.0e-16;
    sp->auger_recomb_coeff = 3.0e-41;
    sp->facet_reflectivity_1 = 1.0e-5;
    sp->facet_reflectivity_2 = 1.0e-5;
    sp->internal_loss = 2000.0;
    sp->peak_wavelength = 1550e-9;
    sp->gain_bandwidth_3db = 60e-9;
    sp->alpha_henry = 5.0;
    sp->injection_current_ma = 200.0;
    sp->injection_current_a = 0.2;
    sp->transparency_current_ma = 20.0;
    sp->temperature_k = OA_T0;
    sp->type = SOA_TYPE_TW;
}

void soa_params_init_1310nm_tw(SOAParams* sp)
{
    if (!sp) return;
    soa_params_init_1550nm_tw(sp);
    sp->peak_wavelength = 1310e-9;
    sp->gain_bandwidth_3db = 50e-9;
    sp->transparency_carrier_density = 1.2e24;
    sp->injection_current_ma = 150.0;
    sp->injection_current_a = 0.15;
}

int soa_state_init(SOAState* ss, const SOAParams* sp,
    int nz, int n_signals) {
    int k;
    if (!ss || !sp || nz < 2) return -1;
    memset(ss, 0, sizeof(SOAState));
    memcpy(&ss->params, sp, sizeof(SOAParams));
    ss->nz = nz;
    ss->dz = sp->length / (double)(nz - 1);
    ss->n_signals = n_signals;
    ss->z = (double*)malloc((size_t)nz * sizeof(double));
    ss->N_z = (double*)malloc((size_t)nz * sizeof(double));
    if (!ss->z || !ss->N_z) { soa_state_free(ss); return -1; }
    for (k = 0; k < nz; k++) { ss->z[k] = k * ss->dz; ss->N_z[k] = 0.0; }
    ss->active_volume = sp->length * sp->width * sp->thickness;
    ss->cross_section_area = sp->width * sp->thickness;
    return 0;
}

void soa_state_free(SOAState* ss) {
    if (!ss) return;
    free(ss->z); ss->z = NULL;
    free(ss->N_z); ss->N_z = NULL;
    ss->nz = 0;
}

double soa_recombination_rate(double N, double A_nr, double B, double C) {
    if (N <= 0.0) return 0.0;
    return A_nr * N + B * N * N + C * N * N * N;
}

double soa_material_gain(double N, double S, double a, double N0, double eps) {
    if (N <= N0 || eps < 0.0) return 0.0;
    return a * (N - N0) / (1.0 + eps * S);
}

double soa_steady_state_carrier(const SOAParams* sp,
    double total_optical_power, double signal_wavelength) {
    double I, qV, A_nr, N, N_prev, S, h_nu, G, R, dN;
    int iter;
    if (!sp) return 0.0;
    I = sp->injection_current_a;
    qV = OA_E_CHARGE * (sp->length * sp->width * sp->thickness);
    A_nr = 1.0 / sp->carrier_lifetime;
    N = sp->transparency_carrier_density * 2.0;
    h_nu = OA_H_PLANCK * OA_C_LIGHT / signal_wavelength;
    S = (sp->confinement_factor > 0.0 && h_nu > 0.0)
        ? total_optical_power * sp->confinement_factor
          / (h_nu * OA_C_LIGHT / (sp->length * sp->confinement_factor) * (sp->width * sp->thickness))
        : 0.0;
    for (iter = 0; iter < 100; iter++) {
        G = soa_material_gain(N, S, sp->differential_gain,
            sp->transparency_carrier_density, sp->nonlinear_gain_coeff);
        R = soa_recombination_rate(N, A_nr,
            sp->bimolecular_recomb_coeff, sp->auger_recomb_coeff);
        dN = I / qV - R - sp->confinement_factor * G * S;
        N_prev = N;
        N += dN * sp->carrier_lifetime * 0.1;
        if (N < 0.0) N = 0.0;
        if (fabs(N - N_prev) < 1e18) break;
    }
    return N;
}

double soa_small_signal_gain_linear(const SOAParams* sp) {
    double N, g_m, Gamma, alpha, L;
    if (!sp) return 1.0;
    Gamma = sp->confinement_factor;
    alpha = sp->internal_loss;
    L = sp->length;
    N = sp->transparency_carrier_density * 3.0;
    g_m = sp->differential_gain * (N - sp->transparency_carrier_density);
    return exp((Gamma * g_m - alpha) * L);
}

double soa_saturated_gain_linear(const SOAParams* sp,
    double p_in_w, double signal_wavelength) {
    double G0, P_sat, G, G_prev, err;
    int iter;
    if (!sp || p_in_w <= 0.0) return 1.0;
    G0 = soa_small_signal_gain_linear(sp);
    P_sat = soa_saturation_output_power_3db(sp);
    if (P_sat <= 0.0) P_sat = 0.01;
    G = G0;
    for (iter = 0; iter < 50; iter++) {
        G_prev = G;
        G = G0 * exp(-(G - 1.0) * p_in_w / P_sat);
        err = fabs(G - G_prev) / (G + 1e-20);
        if (err < 1e-6) break;
        G = 0.5 * (G + G_prev);
    }
    return G;
}

double soa_noise_figure(const SOAParams* sp, double carrier_density) {
    double n_sp, chi;
    if (!sp) return 10.0;
    if (carrier_density <= sp->transparency_carrier_density)
        return 10.0;
    n_sp = carrier_density / (carrier_density - sp->transparency_carrier_density);
    chi = 1.0 + sp->facet_reflectivity_1;
    return 2.0 * n_sp * chi;
}

double soa_saturation_output_power_3db(const SOAParams* sp) {
    double h_nu, A_c, Gamma, a, tau_c, G0;
    if (!sp) return 0.01;
    h_nu = OA_H_PLANCK * OA_C_LIGHT / sp->peak_wavelength;
    A_c = (sp->width * sp->thickness);
    Gamma = sp->confinement_factor;
    a = sp->differential_gain;
    tau_c = sp->carrier_lifetime;
    G0 = soa_small_signal_gain_linear(sp);
    if (Gamma <= 0.0 || a <= 0.0 || tau_c <= 0.0) return 0.01;
    return (h_nu * A_c / (Gamma * a * tau_c)) * log(2.0)
        * G0 / fmax(G0 - 2.0, 1e-6);
}

int soa_propagate(SOAState* ss, int max_iter, double tol) {
    int iz, k, iter;
    double P_total, N, G, g_m;
    (void)max_iter; (void)tol;
    if (!ss || ss->nz < 2) return -1;
    for (iter = 0; iter < 20; iter++) {
        for (iz = 0; iz < ss->nz; iz++) {
            P_total = 0.0;
            for (k = 0; k < ss->n_signals; k++)
                P_total += ss->Ps_fwd[k][iz] + ss->Ps_bwd[k][iz];
            N = soa_steady_state_carrier(&ss->params, P_total,
                ss->params.peak_wavelength);
            ss->N_z[iz] = N;
        }
        for (iz = 0; iz < ss->nz - 1; iz++) {
            g_m = soa_material_gain(ss->N_z[iz], 0.0,
                ss->params.differential_gain,
                ss->params.transparency_carrier_density,
                ss->params.nonlinear_gain_coeff);
            G = ss->params.confinement_factor * g_m
                - ss->params.internal_loss;
            for (k = 0; k < ss->n_signals; k++) {
                double inc = G * ss->Ps_fwd[k][iz] * ss->dz;
                ss->Ps_fwd[k][iz + 1] = ss->Ps_fwd[k][iz] + inc;
                if (ss->Ps_fwd[k][iz + 1] < 0.0)
                    ss->Ps_fwd[k][iz + 1] = 0.0;
            }
        }
    }
    return 0;
}

int soa_simulate(const SOAParams* sp, const OAOperPoint* op,
    SOAResult* result) {
    SOAState* ss;
    if (!sp || !op || !result) return -1;
    memset(result, 0, sizeof(SOAResult));
    ss = (SOAState*)malloc(sizeof(SOAState));
    if (!ss) return -1;
    if (soa_state_init(ss, sp, 100, 1) != 0) { free(ss); return -1; }
    ss->signal_lambda[0] = op->signal_wavelength;
    ss->signal_freq[0] = OA_C_LIGHT / op->signal_wavelength;
    ss->Ps_fwd[0][0] = op->input_power_w;
    soa_propagate(ss, 20, 1e-4);
    {
        double pout = ss->Ps_fwd[0][ss->nz - 1];
        result->output_power_w = pout;
        result->output_power_dbm = 10.0 * log10(pout * 1000.0);
        result->chip_gain_db = 10.0 * log10(pout / op->input_power_w);
        result->fiber_to_fiber_gain_db = result->chip_gain_db - 6.0;
        result->saturation_output_power_3db_db =
            10.0 * log10(soa_saturation_output_power_3db(sp) * 1000.0);
        result->saturation_input_power_3db_db =
            result->saturation_output_power_3db_db - result->chip_gain_db;
        {
            double Navg = 0.0; int k;
            for (k = 0; k < ss->nz; k++) Navg += ss->N_z[k];
            Navg /= ss->nz;
            result->noise_figure_db = soa_noise_figure(sp, Navg);
            result->carrier_lifetime_effective_s = sp->carrier_lifetime;
            result->chirp_hz = 1e9;
        }
        result->converged = 1;
    }
    soa_state_free(ss);
    free(ss);
    return 0;
}

double soa_carrier_recovery_time(const SOAParams* sp,
    double optical_power, double signal_wavelength) {
    double P_sat, tau_c;
    if (!sp) return 100e-12;
    P_sat = soa_saturation_output_power_3db(sp);
    tau_c = sp->carrier_lifetime;
    if (P_sat <= 0.0) return tau_c;
    return tau_c / (1.0 + optical_power / P_sat);
}

int soa_xgm_wavelength_conversion(const SOAParams* sp,
    double pump_wavelength, double probe_wavelength,
    double pump_power_w, double probe_power_w,
    double* converted_power_w) {
    double G_probe, N, h_nu_pump, h_nu_probe, S;
    if (!sp || !converted_power_w) return -1;
    h_nu_pump = OA_H_PLANCK * OA_C_LIGHT / pump_wavelength;
    h_nu_probe = OA_H_PLANCK * OA_C_LIGHT / probe_wavelength;
    S = pump_power_w / (h_nu_pump * OA_C_LIGHT / sp->length * (sp->width * sp->thickness));
    N = soa_steady_state_carrier(sp, pump_power_w, pump_wavelength);
    G_probe = soa_small_signal_gain_linear(sp);
    *converted_power_w = probe_power_w * G_probe * 0.5;
    return 0;
}

double soa_fwm_efficiency(const SOAParams* sp,
    double pump_wavelength, double probe_wavelength,
    double pump_power_w) {
    double delta_lambda, G;
    if (!sp) return 0.0;
    delta_lambda = fabs(pump_wavelength - probe_wavelength);
    G = soa_small_signal_gain_linear(sp);
    return G * G * G * 1e-6 / (1.0 + (delta_lambda / sp->gain_bandwidth_3db)
        * (delta_lambda / sp->gain_bandwidth_3db));
}

double soa_chirp_from_gain(double alpha_henry, double dG_dt, double G) {
    if (G <= 0.0) return 0.0;
    return alpha_henry / (4.0 * M_PI) * dG_dt / G;
}
