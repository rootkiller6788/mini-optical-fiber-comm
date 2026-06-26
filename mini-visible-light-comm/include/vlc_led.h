/**
 * vlc_led.h — LED and Photodetector Models for VLC
 *
 * Models for VLC transmitters (LED/LD) and receivers (PD/APD),
 * including nonlinear LED transfer characteristics, bandwidth
 * limitations, noise sources, and predistortion techniques.
 *
 * References:
 *   - Elgala et al., "OFDM Visible Light Wireless Communication
 *     Based on White LEDs", VTC 2007
 *   - Tsonev et al., "A 3-Gb/s Single-LED OFDM-Based Wireless VLC Link
 *     Using a Gallium Nitride μLED", PTL 2014
 *   - Neokosmidis et al., "Nonlinear Distortion Effects in Optical
 *     OFDM Wireless Systems", JLT 2009
 *   - Schubert, "Light-Emitting Diodes", 2nd ed (2006)
 *
 * Knowledge:
 *   L1: LED I-V, P-I curves; PD responsivity; NEP
 *   L2: LED bandwidth, modulation response
 *   L3: Volterra series for nonlinear model
 *   L5: LED predistortion, memory polynomial
 *   L6: LED nonlinearity compensation
 */

#ifndef VLC_LED_H
#define VLC_LED_H

#include "vlc_common.h"
#include <stddef.h>
#include <math.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ── LED Model Parameters ──────────────────────────────────────────── */

/**
 * Initialize a white phosphor LED transmitter with typical parameters.
 *
 * Typical white LED (blue chip + YAG:Ce phosphor):
 *   - P_t = 20 mW radiant (equivalent ~60 lm/W luminous)
 *   - Phi_1/2 = 15° (narrow-beam) to 60° (wide-beam)
 *   - f_3dB = 2-5 MHz (phosphor-limited)
 *   - tau_c = 50-100 ns
 *
 * @param tx    output struct to initialize
 * @param type  LED type
 */
void vlc_led_init(vlc_tx_t *tx, vlc_tx_type_t type);

/**
 * Get the modulation transfer function (frequency response) of an LED.
 *
 * H_LED(f) = 1 / sqrt(1 + (f / f_3dB)^2)
 *
 * This is the small-signal response due to minority carrier recombination.
 * For phosphor white LEDs, this is dominated by the slow phosphor decay.
 *
 * L2: LED bandwidth limitation — fundamental constraint on VLC data rate.
 *
 * @param f       frequency in Hz
 * @param f_3dB   3-dB modulation bandwidth in Hz
 * @return        |H_LED(f)| magnitude response
 */
double vlc_led_mtf(double f, double f_3dB);

/**
 * Compute the LED nonlinear P-I (power-current) transfer characteristic
 * using a 3rd-order polynomial model.
 *
 * P_out(I) = eta_slope * (I - I_th) + k2 * (I - I_th)^2 + k3 * (I - I_th)^3
 *
 * For I < I_th (below threshold): P_out = 0.
 *
 * L3: Polynomial nonlinear model — captures LED compression and
 *     intermodulation distortion.
 *
 * @param tx       LED parameters (slope efficiency, nonlinear coeffs)
 * @param current  drive current (A)
 * @param i_th     threshold current (A), typically 0 for LEDs
 * @return         output optical power (W)
 */
double vlc_led_pi_curve(const vlc_tx_t *tx, double current, double i_th);

/**
 * Compute the LED dynamic resistance at a given bias current.
 *
 * r_d = dV/dI ≈ n*V_T / I_bias (for forward-biased diode)
 * where V_T = kT/q is thermal voltage (~26 mV at 300K).
 *
 * @param i_bias  bias current (A)
 * @param n       ideality factor (1.0-2.0)
 * @return        dynamic resistance (Ohm)
 */
double vlc_led_dynamic_resistance(double i_bias, double n);

/**
 * Compute LED quantum efficiency.
 *
 * eta_QE = (P_opt / h*nu) / (I / q)
 *         = (P_opt * q) / (I * h*nu)
 *
 * @param p_opt     optical output power (W)
 * @param current   drive current (A)
 * @param lambda_nm peak wavelength (nm)
 * @return          external quantum efficiency (0..1)
 */
double vlc_led_quantum_efficiency(double p_opt, double current, double lambda_nm);

/**
 * Compute LED wall-plug efficiency.
 *
 * eta_WPE = P_opt / (I * V_f)
 *
 * @param p_opt      optical power (W)
 * @param current    drive current (A)
 * @param v_forward  forward voltage (V)
 * @return           wall-plug efficiency (0..1)
 */
double vlc_led_wall_plug_efficiency(double p_opt, double current, double v_forward);

/**
 * LED memory polynomial predistorter coefficients.
 *
 * L5: Digital predistortion (DPD) to compensate LED nonlinearity.
 * Uses an indirect learning architecture with memory polynomial:
 *
 * y(n) = sum_{k=1}^{K} sum_{q=0}^{Q} a_{kq} * x(n-q) * |x(n-q)|^{k-1}
 *
 * For LED, typically K=3 (up to 5th order), Q=1-2 memory taps.
 */
typedef struct {
    int    order_k;          /* nonlinearity order K */
    int    memory_q;         /* memory depth Q */
    double *coeffs;          /* a_{kq} matrix: [K][Q+1], row-major */
    int    coeffs_allocated; /* internal flag */
} vlc_led_dpd_t;

/**
 * Initialize LED digital predistorter.
 *
 * @param dpd    DPD struct to initialize
 * @param order  nonlinearity order K (odd: 3, 5, 7)
 * @param memory memory depth Q
 */
int  vlc_led_dpd_init(vlc_led_dpd_t *dpd, int order, int memory);

/**
 * Free DPD coefficient memory.
 */
void vlc_led_dpd_free(vlc_led_dpd_t *dpd);

/**
 * Apply memory polynomial predistortion to a sample.
 *
 * @param dpd      predistorter
 * @param x        input sample (desired linear output)
 * @param history  past input samples (length = memory+1, history[0] = x(n))
 * @return         predistorted sample
 */
double vlc_led_dpd_apply(const vlc_led_dpd_t *dpd, double x,
                          const double *history);

/**
 * Train DPD coefficients using indirect learning (LS estimation).
 *
 * @param dpd        DPD struct (output coefficients stored here)
 * @param x_desired  desired output samples (N samples)
 * @param x_actual   actual (distorted) output samples
 * @param n_samples  number of training samples
 */
void vlc_led_dpd_train(vlc_led_dpd_t *dpd,
                        const double *x_desired,
                        const double *x_actual,
                        int n_samples);

/* ── Photodetector Models ──────────────────────────────────────────── */

/**
 * Initialize a PIN photodiode receiver with typical parameters.
 *
 * @param rx   output receiver struct
 * @param type receiver type
 */
void vlc_rx_init(vlc_rx_t *rx, vlc_rx_type_t type);

/**
 * Compute total noise at the receiver.
 *
 * Total noise variance = sigma_shot^2 + sigma_thermal^2
 *
 * sigma_shot^2 = 2*q*(I_signal + I_dark + I_background)*B
 * sigma_thermal^2 = 4*k_B*T*B / R_L
 *
 * @param rx         receiver parameters
 * @param p_opt      received optical power (W)
 * @param bandwidth  noise bandwidth (Hz)
 * @param temp       temperature (K)
 * @param shot_out   output shot noise variance (A^2)
 * @param thermal_out output thermal noise variance (A^2)
 * @return           total noise variance (A^2)
 */
double vlc_rx_total_noise(const vlc_rx_t *rx, double p_opt,
                           double bandwidth, double temp,
                           double *shot_out, double *thermal_out);

/**
 * Compute APD multiplication gain M_opt for given bias voltage.
 *
 * M_opt = 1 / [1 - (V_bias / V_br)^n]
 * where V_br is breakdown voltage and n ≈ 2-6.
 *
 * @param v_bias  reverse bias voltage (V)
 * @param v_br    breakdown voltage (V)
 * @param n       material parameter
 * @return        multiplication gain M
 */
double vlc_apd_gain(double v_bias, double v_br, double n);

/**
 * Compute APD excess noise factor.
 *
 * F(M) = k_A * M + (1 - k_A) * (2 - 1/M)
 * where k_A is the ionization coefficient ratio.
 * For Si APD: k_A ≈ 0.02-0.05; for InGaAs APD: k_A ≈ 0.5-0.7.
 *
 * @param M   multiplication gain
 * @param k_A ionization coefficient ratio
 * @return    excess noise factor F
 */
double vlc_apd_excess_noise(double M, double k_A);

/**
 * Compute minimum detectable optical power (sensitivity).
 *
 * P_min = (Q * sqrt(N_total)) / R
 * where Q = sqrt(2) * erfc^{-1}(2*BER_target)
 *
 * @param rx         receiver
 * @param bandwidth  noise bandwidth (Hz)
 * @param ber_target target BER (e.g., 1e-3, 1e-9)
 * @param temp       temperature (K)
 * @return           optical sensitivity in W
 */
double vlc_rx_sensitivity(const vlc_rx_t *rx, double bandwidth,
                           double ber_target, double temp);

/**
 * Compute signal-to-noise ratio for a given received power.
 *
 * L1: Core VLC link metric.
 *
 * @param rx        receiver
 * @param p_opt     received optical power (W)
 * @param bandwidth noise bandwidth (Hz)
 * @param temp      temperature (K)
 * @return          electrical SNR (linear)
 */
double vlc_rx_snr(const vlc_rx_t *rx, double p_opt,
                   double bandwidth, double temp);

/**
 * Estimate CIE photopic luminous efficiency V(lambda) for given wavelength.
 * Uses a 5th-order Gaussian approximation of the CIE 1931 V(lambda) curve,
 * centered at 555 nm (peak photopic sensitivity).
 *
 * @param lambda_nm  wavelength in nm
 * @return           V(lambda) between 0 and 1
 */
double vlc_photopic_efficiency(double lambda_nm);

/**
 * Convert radiant flux (W) to luminous flux (lm) using CIE photopic curve.
 *
 * Phi_v = 683 * V(lambda) * Phi_e
 *
 * @param radiant_w  radiant flux in W
 * @param lambda_nm  wavelength in nm
 * @return           luminous flux in lm
 */
double vlc_radiant_to_luminous(double radiant_w, double lambda_nm);

#ifdef __cplusplus
}
#endif

#endif /* VLC_LED_H */
