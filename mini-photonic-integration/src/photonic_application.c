/**
 * @file photonic_application.c
 * @brief Application-level functions for photonic integration (L7)
 *
 * Implements real-world application scenarios:
 * - 100G/400G datacom transceiver PIC design and link analysis
 * - Coherent optical receiver (DP-QPSK) signal chain
 * - Optical Phased Array (OPA) for LiDAR beam steering
 * - WDM system crosstalk and OSNR analysis
 *
 * Reference: "Silicon Photonics Design" - Chrostowski & Hochberg (2015)
 *            "Fiber-Optic Communication Systems" - Agrawal (2021)
 *            IEEE 802.3bs 400G Ethernet specifications
 */

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <complex.h>
#include "photonic_defs.h"
#include "photonic_design.h"
#include "photonic_coupled_mode.h"
#include "photonic_modeling.h"

/* Forward declarations */
static double erfc_inv(double y);

/* ==========================================================================
 * L7: 100G Datacom Transceiver PIC Design
 * ========================================================================== */

/**
 * @brief Initialize CWDM4 transceiver specification per IEEE 802.3bs.
 *
 * 100GBASE-CWDM4: 4x25G NRZ or 4x25G PAM4 over duplex SMF.
 * Reach: 2km over SMF with BER < 1e-12 (pre-FEC).
 */
void photonic_cwdm4_spec_init(photonic_cwdm4_spec_t *spec) {
    if (!spec) return;
    spec->wavelengths_nm[0] = 1271.0;
    spec->wavelengths_nm[1] = 1291.0;
    spec->wavelengths_nm[2] = 1311.0;
    spec->wavelengths_nm[3] = 1331.0;
    spec->tx_power_dbm = -6.5;
    spec->rx_sensitivity_dbm_OMA = -11.5;
    spec->link_budget_db = 4.0;
    spec->fiber_length_km = 2.0;
    spec->fiber_loss_db_per_km = 0.43;
}

/**
 * @brief Design CWDM4 MUX/DEMUX using cascaded MZI lattice.
 *
 * A 4-channel MZI lattice filter uses 3 stages of MZI with
 * specific Delta_L values to separate wavelengths.
 *
 * For CWDM4 with ~20nm spacing:
 *   FSR = 4 * 20nm = 80nm
 *   Delta_L_1 = c0/(n_g*FSR)  (stage 1: separates {1,3} from {2,4})
 *   Delta_L_2 = 2*Delta_L_1  (stage 2: finer separation)
 *
 * @param spec      CWDM4 specification
 * @param n_eff     Effective index of MZI waveguides
 * @param n_g       Group index
 * @param spacing_nm Channel spacing (nm)
 * @param delta_L_out Array of 3 Delta_L values (um)
 */
void photonic_cwdm4_mzi_mux_design(photonic_cwdm4_spec_t *spec,
                                    double n_eff, double n_g,
                                    double spacing_nm, double *delta_L_out) {
    if (!spec || !delta_L_out) return;
    double lambda_c = 1311e-9;
    (void)lambda_c;
    double c0 = PHOTONIC_C0;
    /* Stage 1: FSR = 2*spacing_nm, separates odd and even channels */
    double fsr1 = spacing_nm * 2.0 * 1e-9;
    delta_L_out[0] = c0 / (n_g * fsr1 * c0 / lambda_c) * 1e6;
    /* Stage 2: FSR = 4*spacing_nm */
    double fsr2 = spacing_nm * 4.0 * 1e-9;
    delta_L_out[1] = c0 / (n_g * fsr2 * c0 / lambda_c) * 1e6 / 2.0;
    /* Stage 3: final channel selection */
    delta_L_out[2] = delta_L_out[1] / 2.0;
    (void)n_eff;
}

/**
 * @brief Compute OSNR for a CWDM4 link.
 *
 * OSNR (dB, 0.1nm RB) = P_sig(dBm) - P_ASE(dBm, 0.1nm)
 *
 * ASE noise from EDFA (if used):
 * P_ASE = 2*n_sp*h*nu*(G-1)*B_o
 * n_sp = amplifier spontaneous emission factor (~1.5-3)
 */
double photonic_cwdm4_osnr(double p_sig_dbm, double n_sp, double gain_linear,
                            double noise_bandwidth_hz) {
    double h = PHOTONIC_H;
    double nu = PHOTONIC_C0 / 1311e-9;
    double p_ase_w = 2.0 * n_sp * h * nu * (gain_linear - 1.0) * noise_bandwidth_hz;
    double p_ase_dbm = photonic_watts_to_dbm(p_ase_w);
    return p_sig_dbm - p_ase_dbm;
}

/* ==========================================================================
 * L7: Coherent Optical Receiver (DP-QPSK)
 * ========================================================================== */

void photonic_coherent_rx_init(photonic_coherent_rx_t *rx) {
    if (!rx) return;
    rx->lo_power_dbm = 15.0;
    rx->signal_power_dbm = -20.0;
    rx->pd_responsivity = 0.8;
    rx->pd_dark_current_na = 50.0;
    rx->bandwidth_ghz = 32.0;
    rx->temperature_k = 300.0;
    rx->load_resistance_ohm = 50.0;
}

/**
 * @brief Compute SNR for coherent receiver in shot-noise limit.
 * SNR = R*P_s / (q*BW)  per polarization, per quadrature.
 */
double photonic_coherent_rx_snr_shot(photonic_coherent_rx_t *rx) {
    if (!rx) return 0.0;
    double p_sig_w = photonic_dbm_to_watts(rx->signal_power_dbm);
    double i_sig = rx->pd_responsivity * p_sig_w;
    double i_shot2 = 2.0 * PHOTONIC_Q * i_sig * rx->bandwidth_ghz * 1e9;
    return (i_sig * i_sig) / i_shot2;
}

/**
 * @brief BER for QPSK with coherent detection.
 * BER_QPSK = (1/2)*erfc(sqrt(SNR/2))
 * Approximated as: BER ~ 0.5*exp(-SNR/2)/sqrt(pi*SNR/2) for SNR > 5
 */
double photonic_coherent_rx_ber_qpsk(photonic_coherent_rx_t *rx) {
    double snr = photonic_coherent_rx_snr_shot(rx);
    if (snr < 0.01) return 0.5;
    return 0.5 * erfc(sqrt(snr / 2.0));
}

/* ==========================================================================
 * L7: Optical Phased Array (OPA) for LiDAR Beam Steering
 * ========================================================================== */

/**
 * @brief OPA beam steering using waveguide array.
 *
 * Far-field intensity pattern for N-element phased array with
 * uniform spacing d and phase gradient Delta_phi:
 *
 * I(theta) = I_element(theta) * |sin(N*Psi/2)/sin(Psi/2)|^2
 *
 * where Psi = k0*d*sin(theta) + Delta_phi
 *
 * Steering angle: theta_steer = arcsin(-Delta_phi*lambda/(2*pi*d))
 * Beam width (FWHM): Delta_theta ~ lambda/(N*d*cos(theta))  (rad)
 * Grating lobe free condition: d < lambda/2
 *
 * Reference: "Optical Phased Array LiDAR" - Sun et al. (Nature, 2013)
 *            "Silicon Photonics for LiDAR" - Heck (2017)
 */
void photonic_opa_init(photonic_opa_t *opa, int n_elements) {
    if (!opa) return;
    opa->n_elements = n_elements;
    opa->spacing_um = 1.0;
    opa->wavelength_nm = 1550.0;
    opa->phase_step_rad = 0.0;
    opa->element_width_um = 0.5;
}

/**
 * @brief Compute far-field steering angle for given phase gradient.
 * theta_steer = arcsin(-Delta_phi*lambda/(2*pi*d))  [rad]
 */
double photonic_opa_steering_angle(photonic_opa_t *opa) {
    if (!opa) return 0.0;
    double lambda = opa->wavelength_nm * 1e-9;
    double d = opa->spacing_um * 1e-6;
    double arg = -opa->phase_step_rad * lambda / (2.0 * PHOTONIC_PI * d);
    if (arg > 1.0) arg = 1.0;
    if (arg < -1.0) arg = -1.0;
    return asin(arg);
}

/**
 * @brief Far-field array factor at angle theta (rad).
 * AF(theta) = sin(N*Psi/2) / sin(Psi/2)
 * Psi = k0*d*sin(theta) + Delta_phi
 */
double photonic_opa_array_factor(photonic_opa_t *opa, double theta_rad) {
    if (!opa) return 1.0;
    double lambda = opa->wavelength_nm * 1e-9;
    double d = opa->spacing_um * 1e-6;
    double k0 = 2.0 * PHOTONIC_PI / lambda;
    double Psi = k0 * d * sin(theta_rad) + opa->phase_step_rad;
    int N = opa->n_elements;
    if (fabs(Psi) < 1e-15) return (double)N;
    return sin(N * Psi / 2.0) / sin(Psi / 2.0);
}

/**
 * @brief Beam width (FWHM) in radians.
 * Delta_theta ~ lambda/(N*d*cos(theta)) for small angles.
 */
double photonic_opa_beam_width(photonic_opa_t *opa, double theta_steer_rad) {
    if (!opa || opa->n_elements <= 0) return 0.0;
    double lambda = opa->wavelength_nm * 1e-9;
    double d = opa->spacing_um * 1e-6;
    double cos_theta = cos(theta_steer_rad);
    if (cos_theta < 0.1) cos_theta = 0.1;
    return lambda / (opa->n_elements * d * cos_theta);
}

/**
 * @brief Maximum steering angle before grating lobes appear.
 * theta_max = arcsin(lambda/d - 1) for given spacing.
 * For d = lambda/2: theta_max = 90 degrees (full FOV).
 */
double photonic_opa_max_steering_angle(photonic_opa_t *opa) {
    if (!opa) return 0.0;
    double lambda = opa->wavelength_nm * 1e-9;
    double d = opa->spacing_um * 1e-6;
    double sin_max = lambda / d - 1.0;
    if (sin_max < -1.0) return 0.0;
    if (sin_max > 1.0) return PHOTONIC_PI / 2.0;
    return asin(sin_max);
}

/* ==========================================================================
 * L7: WDM System Crosstalk and OSNR Analysis
 * ========================================================================== */

/**
 * @brief Compute power penalty from inter-channel crosstalk.
 *
 * For N channels with per-channel crosstalk XT_dB:
 * Penalty(dB) = -10*log10(1 - (N-1)*10^(XT_dB/10))
 *
 * This is the homodyne crosstalk penalty (same nominal wavelength).
 * Heterodyne crosstalk (different wavelengths) is suppressed by
 * the receiver electrical filter bandwidth.
 *
 * @param n_channels    Number of WDM channels
 * @param xt_per_ch_db  Crosstalk per adjacent channel (dB, negative)
 * @return              Power penalty at BER=1e-12 (dB)
 */
double photonic_wdm_crosstalk_penalty(int n_channels, double xt_per_ch_db) {
    if (n_channels <= 1) return 0.0;
    double xt_linear = pow(10.0, xt_per_ch_db / 10.0);
    double total_xt = (n_channels - 1) * xt_linear;
    if (total_xt >= 0.5) return INFINITY;
    return -10.0 * log10(1.0 - total_xt);
}

/**
 * @brief Required OSNR for given modulation format (back-to-back).
 *
 * At BER = 1e-3 (typical FEC threshold):
 *   QPSK:    OSNR_req ~ 12.5 dB (0.1nm RB)
 *   16-QAM:  OSNR_req ~ 19.0 dB
 *   64-QAM:  OSNR_req ~ 25.0 dB
 *
 * These are theoretical limits; practical implementations add ~1-2 dB.
 */
double photonic_required_osnr_db(int modulation_order, double ber_target) {
    double snr_per_bit;
    if (ber_target < 1e-15) ber_target = 1e-15;
    if (ber_target > 0.1) ber_target = 0.1;
    if (modulation_order <= 4) {
        /* QPSK: BER = 0.5*erfc(sqrt(Eb/N0)) */
        snr_per_bit = 2.0 * erfc_inv(2.0 * ber_target);
        snr_per_bit = snr_per_bit * snr_per_bit;
    } else if (modulation_order <= 16) {
        snr_per_bit = 2.0 * erfc_inv(2.0 * ber_target);
        snr_per_bit = snr_per_bit * snr_per_bit * 2.5;
    } else {
        snr_per_bit = 2.0 * erfc_inv(2.0 * ber_target);
        snr_per_bit = snr_per_bit * snr_per_bit * 6.0;
    }
    return 10.0 * log10(snr_per_bit) + 3.0;
}

/** Inverse complementary error function approximation */
static double erfc_inv(double y) {
    if (y >= 2.0) return -10.0;
    if (y <= 0.0) return 10.0;
    double x = sqrt(-2.0 * log(y / 2.0));
    return x - (2.30753 + 0.27061*x) / (1.0 + 0.99229*x + 0.04481*x*x);
}

/* ==========================================================================
 * L8: Advanced — Stochastic PIC Yield Analysis with Bayesian Priors
 * ========================================================================== */

/**
 * @brief Bayesian yield estimation with prior distribution on fabrication
 * parameter variations.
 *
 * P(Yield | Data) α P(Data | Yield) * P(Yield)
 *
 * where P(Data | Yield) = binomial likelihood of observed pass/fail data,
 * P(Yield) is a Beta prior representing foundry process maturity.
 *
 * MAP estimate: Yield_MAP = (alpha + n_pass - 1)/(alpha+beta + n_total - 2)
 *
 * This is used for technology qualification and corner model validation
 * in commercial foundry PDKs (IMEC, GlobalFoundries, Tower).
 */
double photonic_bayesian_yield(int n_pass, int n_total,
                                double prior_alpha, double prior_beta) {
    if (n_total <= 0) return prior_alpha / (prior_alpha + prior_beta);
    double alpha_post = prior_alpha + n_pass;
    double beta_post = prior_beta + (n_total - n_pass);
    return alpha_post / (alpha_post + beta_post);
}
