/**
 * vlc_led.c — LED and Photodetector Models Implementation
 */

#include "vlc_led.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

void vlc_led_init(vlc_tx_t *tx, vlc_tx_type_t type)
{
    if (!tx) return;
    memset(tx, 0, sizeof(*tx));
    tx->type = type;
    switch (type) {
    case VLC_TX_LED_WHITE_PHOSPHOR:
        tx->radiant_power    = 0.020;
        tx->semi_angle       = 60.0 * M_PI / 180.0;
        tx->lambertian_order = vlc_lambertian_order(tx->semi_angle);
        tx->bandwidth_3db    = 3.0e6;
        tx->carrier_lifetime = 1.0 / (2.0 * M_PI * tx->bandwidth_3db);
        tx->bias_current     = 0.020;
        tx->slope_efficiency = 0.3;
        tx->nonlinear_k2     = 0.05;
        tx->nonlinear_k3     = 0.01;
        tx->wavelength_peak  = 450.0;
        tx->fwhm             = 30.0;
        break;
    case VLC_TX_LED_RGB:
        tx->radiant_power    = 0.030;
        tx->semi_angle       = 30.0 * M_PI / 180.0;
        tx->lambertian_order = vlc_lambertian_order(tx->semi_angle);
        tx->bandwidth_3db    = 10.0e6;
        tx->carrier_lifetime = 1.0 / (2.0 * M_PI * tx->bandwidth_3db);
        tx->bias_current     = 0.020;
        tx->slope_efficiency = 0.4;
        tx->nonlinear_k2     = 0.03;
        tx->nonlinear_k3     = 0.005;
        tx->wavelength_peak  = 530.0;
        tx->fwhm             = 20.0;
        break;
    case VLC_TX_LED_MICRO:
        tx->radiant_power    = 0.005;
        tx->semi_angle       = 20.0 * M_PI / 180.0;
        tx->lambertian_order = vlc_lambertian_order(tx->semi_angle);
        tx->bandwidth_3db    = 200.0e6;
        tx->carrier_lifetime = 1.0 / (2.0 * M_PI * tx->bandwidth_3db);
        tx->bias_current     = 0.010;
        tx->slope_efficiency = 0.5;
        tx->nonlinear_k2     = 0.01;
        tx->nonlinear_k3     = 0.002;
        tx->wavelength_peak  = 450.0;
        tx->fwhm             = 25.0;
        break;
    case VLC_TX_LASER_DIODE:
        tx->radiant_power    = 0.050;
        tx->semi_angle       = 5.0 * M_PI / 180.0;
        tx->lambertian_order = vlc_lambertian_order(tx->semi_angle);
        tx->bandwidth_3db    = 1.0e9;
        tx->carrier_lifetime = 1.0 / (2.0 * M_PI * tx->bandwidth_3db);
        tx->bias_current     = 0.030;
        tx->slope_efficiency = 0.8;
        tx->nonlinear_k2     = 0.0;
        tx->nonlinear_k3     = 0.0;
        tx->wavelength_peak  = 650.0;
        tx->fwhm             = 2.0;
        break;
    case VLC_TX_OLED:
        tx->radiant_power    = 0.010;
        tx->semi_angle       = 60.0 * M_PI / 180.0;
        tx->lambertian_order = vlc_lambertian_order(tx->semi_angle);
        tx->bandwidth_3db    = 100.0e3;
        tx->carrier_lifetime = 1.0 / (2.0 * M_PI * tx->bandwidth_3db);
        tx->bias_current     = 0.050;
        tx->slope_efficiency = 0.1;
        tx->nonlinear_k2     = 0.02;
        tx->nonlinear_k3     = 0.01;
        tx->wavelength_peak  = 550.0;
        tx->fwhm             = 100.0;
        break;
    case VLC_TX_QUANTUM_DOT:
        tx->radiant_power    = 0.015;
        tx->semi_angle       = 40.0 * M_PI / 180.0;
        tx->lambertian_order = vlc_lambertian_order(tx->semi_angle);
        tx->bandwidth_3db    = 50.0e6;
        tx->carrier_lifetime = 1.0 / (2.0 * M_PI * tx->bandwidth_3db);
        tx->bias_current     = 0.015;
        tx->slope_efficiency = 0.35;
        tx->nonlinear_k2     = 0.01;
        tx->nonlinear_k3     = 0.003;
        tx->wavelength_peak  = 620.0;
        tx->fwhm             = 30.0;
        break;
    default: break;
    }
}

double vlc_led_mtf(double f, double f_3dB)
{
    if (f_3dB <= 0.0) return 1.0;
    double ratio = f / f_3dB;
    return 1.0 / sqrt(1.0 + ratio * ratio);
}

double vlc_led_pi_curve(const vlc_tx_t *tx, double current, double i_th)
{
    if (!tx) return 0.0;
    if (current <= i_th) return 0.0;
    double delta = current - i_th;
    double p_lin = tx->slope_efficiency * delta;
    double p_nl  = tx->nonlinear_k2 * delta * delta
                 + tx->nonlinear_k3 * delta * delta * delta;
    double p_out = p_lin + p_nl;
    return p_out > 0.0 ? p_out : 0.0;
}

double vlc_led_dynamic_resistance(double i_bias, double n)
{
    if (i_bias <= 0.0) return INFINITY;
    double V_T = VLC_KB * VLC_T0 / VLC_Q;
    return n * V_T / i_bias;
}

double vlc_led_quantum_efficiency(double p_opt, double current, double lambda_nm)
{
    if (current <= 0.0) return 0.0;
    double E_photon = vlc_photon_energy(lambda_nm);
    if (E_photon <= 0.0) return 0.0;
    double photons_out = p_opt / E_photon;
    double electrons_in = current / VLC_Q;
    double eta = photons_out / electrons_in;
    return (eta >= 0.0 && eta <= 1.0) ? eta : 0.0;
}

double vlc_led_wall_plug_efficiency(double p_opt, double current, double v_forward)
{
    if (current <= 0.0 || v_forward <= 0.0) return 0.0;
    double eta = p_opt / (current * v_forward);
    return (eta >= 0.0 && eta <= 1.0) ? eta : 0.0;
}

int vlc_led_dpd_init(vlc_led_dpd_t *dpd, int order, int memory)
{
    if (!dpd) return -1;
    if (order < 1 || order > 15) return -1;
    if (memory < 0 || memory > 10) return -1;
    dpd->order_k  = order;
    dpd->memory_q = memory;
    int n_coeffs  = order * (memory + 1);
    dpd->coeffs   = (double *)calloc((size_t)n_coeffs, sizeof(double));
    if (!dpd->coeffs) return -1;
    dpd->coeffs_allocated = 1;
    return 0;
}

void vlc_led_dpd_free(vlc_led_dpd_t *dpd)
{
    if (!dpd) return;
    if (dpd->coeffs_allocated && dpd->coeffs) {
        free(dpd->coeffs);
        dpd->coeffs = NULL;
        dpd->coeffs_allocated = 0;
    }
}

double vlc_led_dpd_apply(const vlc_led_dpd_t *dpd, double x,
                          const double *history)
{
    if (!dpd || !dpd->coeffs || !history) return x;
    double y = 0.0;
    for (int k = 0; k < dpd->order_k; k++) {
        for (int q = 0; q <= dpd->memory_q; q++) {
            int idx = k * (dpd->memory_q + 1) + q;
            double xn = history[q];
            double mag_pow = pow(fabs(xn), (double)k);
            y += dpd->coeffs[idx] * xn * mag_pow;
        }
    }
    return y;
}

void vlc_led_dpd_train(vlc_led_dpd_t *dpd,
                        const double *x_desired,
                        const double *x_actual,
                        int n_samples)
{
    if (!dpd || !dpd->coeffs || !x_desired || !x_actual || n_samples <= 0)
        return;
    int K = dpd->order_k;
    int Q = dpd->memory_q;
    for (int i = 0; i < K * (Q + 1); i++) dpd->coeffs[i] = 0.0;
    if (K >= 1) dpd->coeffs[0] = 1.0;
    double lr = 0.01;
    for (int iter = 0; iter < 100; iter++) {
        for (int n = Q; n < n_samples; n++) {
            double hist[16];
            for (int q = 0; q <= Q; q++)
                hist[q] = (n - q >= 0) ? x_actual[n - q] : 0.0;
            double y_hat = vlc_led_dpd_apply(dpd, x_actual[n], hist);
            double err   = x_desired[n] - y_hat;
            for (int k = 0; k < K; k++) {
                for (int q = 0; q <= Q; q++) {
                    int idx = k * (Q + 1) + q;
                    double xn = hist[q];
                    double mag_pow = pow(fabs(xn), (double)k);
                    double grad = -2.0 * err * xn * mag_pow;
                    dpd->coeffs[idx] -= lr * grad;
                }
            }
        }
    }
}

void vlc_rx_init(vlc_rx_t *rx, vlc_rx_type_t type)
{
    if (!rx) return;
    memset(rx, 0, sizeof(*rx));
    rx->type = type;
    switch (type) {
    case VLC_RX_PIN_PD:
        rx->responsivity        = 0.4;
        rx->active_area         = 1.0e-4;
        rx->capacitance         = 10.0e-12;
        rx->dark_current        = 1.0e-9;
        rx->noise_equivalent_power = 1.0e-14;
        rx->load_resistance     = 1000.0;
        rx->transimpedance_gain = 10000.0;
        rx->fov_half_angle      = 60.0 * M_PI / 180.0;
        rx->optical_filter_gain = 0.9;
        rx->refractive_index    = 1.5;
        break;
    case VLC_RX_APD:
        rx->responsivity        = 0.5;
        rx->active_area         = 0.5e-4;
        rx->capacitance         = 2.0e-12;
        rx->dark_current        = 10.0e-9;
        rx->noise_equivalent_power = 5.0e-15;
        rx->load_resistance     = 500.0;
        rx->transimpedance_gain = 5000.0;
        rx->fov_half_angle      = 45.0 * M_PI / 180.0;
        rx->optical_filter_gain = 0.85;
        rx->refractive_index    = 1.5;
        break;
    case VLC_RX_CCD:
        rx->responsivity        = 0.3;
        rx->active_area         = 1.0e-10;
        rx->capacitance         = 50.0e-12;
        rx->dark_current        = 100.0e-12;
        rx->noise_equivalent_power = 1.0e-13;
        rx->load_resistance     = 10000.0;
        rx->transimpedance_gain = 1000.0;
        rx->fov_half_angle      = 30.0 * M_PI / 180.0;
        rx->optical_filter_gain = 0.7;
        rx->refractive_index    = 1.5;
        break;
    case VLC_RX_SPAD:
        rx->responsivity        = 1.0e6;
        rx->active_area         = 1.0e-12;
        rx->capacitance         = 1.0e-12;
        rx->dark_current        = 1.0e-12;
        rx->noise_equivalent_power = 1.0e-18;
        rx->load_resistance     = 1000.0;
        rx->transimpedance_gain = 1.0e6;
        rx->fov_half_angle      = 20.0 * M_PI / 180.0;
        rx->optical_filter_gain = 0.95;
        rx->refractive_index    = 1.5;
        break;
    default: break;
    }
}

double vlc_rx_total_noise(const vlc_rx_t *rx, double p_opt,
                           double bandwidth, double temp,
                           double *shot_out, double *thermal_out)
{
    if (!rx) return 0.0;
    double r       = rx->responsivity;
    double i_sig   = r * p_opt;
    double i_dark  = rx->dark_current;
    double i_total = i_sig + i_dark;
    double shot_var = vlc_shot_noise_var(i_total, bandwidth);
    double th_var   = vlc_thermal_noise_var(temp, bandwidth, rx->load_resistance);
    if (shot_out)   *shot_out   = shot_var;
    if (thermal_out) *thermal_out = th_var;
    return shot_var + th_var;
}

double vlc_apd_gain(double v_bias, double v_br, double n)
{
    if (v_bias >= v_br) return 1000.0;
    if (v_bias <= 0.0)   return 1.0;
    double ratio = v_bias / v_br;
    double denom = 1.0 - pow(ratio, n);
    if (denom <= 1e-6) return 1000.0;
    return 1.0 / denom;
}

double vlc_apd_excess_noise(double M, double k_A)
{
    if (M <= 1.0) return 1.0;
    return k_A * M + (1.0 - k_A) * (2.0 - 1.0 / M);
}

double vlc_rx_sensitivity(const vlc_rx_t *rx, double bandwidth,
                           double ber_target, double temp)
{
    if (!rx || bandwidth <= 0.0) return 0.0;
    double q_req = sqrt(2.0) * vlc_q_inv(ber_target);
    double i_dark      = rx->dark_current;
    double shot_var    = vlc_shot_noise_var(i_dark, bandwidth);
    double thermal_var = vlc_thermal_noise_var(temp, bandwidth, rx->load_resistance);
    double noise_var   = shot_var + thermal_var;
    double noise_rms   = sqrt(noise_var);
    double p_min = (q_req * noise_rms) / rx->responsivity;
    return p_min > 0.0 ? p_min : 0.0;
}

double vlc_rx_snr(const vlc_rx_t *rx, double p_opt,
                   double bandwidth, double temp)
{
    if (!rx) return 0.0;
    double shot_var, thermal_var;
    vlc_rx_total_noise(rx, p_opt, bandwidth, temp, &shot_var, &thermal_var);
    return vlc_snr_electrical(rx->responsivity, p_opt, shot_var, thermal_var);
}

double vlc_photopic_efficiency(double lambda_nm)
{
    double lambda_peak = 555.0;
    double sigma       = 41.0;
    double diff = lambda_nm - lambda_peak;
    return exp(-0.5 * (diff * diff) / (sigma * sigma));
}

double vlc_radiant_to_luminous(double radiant_w, double lambda_nm)
{
    double v_lambda = vlc_photopic_efficiency(lambda_nm);
    return 683.0 * v_lambda * radiant_w;
}
