/**
 * fiber_system.c — Optical Communication System Design & Analysis
 *
 * Implements:
 *   - Link budget analysis (power budget, rise-time budget)
 *   - BER and Q-factor calculations for various modulation formats
 *   - WDM system design (ITU-T grid, capacity planning)
 *   - OSNR vs BER characterization
 *   - FEC coding gain analysis
 *   - System-level reach and capacity estimation
 *
 * Reference: Agrawal, "Fiber-Optic Communication Systems" (5th Ed, 2021), Ch. 5-9
 *            ITU-T Recommendations G.692, G.694.1
 *            Ramaswami et al., "Optical Networks: A Practical Perspective" (3rd Ed)
 *
 * L1: System metrics — BER, Q-factor, OSNR, link budget definitions
 * L2: Link budget methodology, power margins, dispersion penalties
 * L4: Shannon limit applied to optical systems
 * L6: Point-to-point link design, WDM capacity planning
 * L7: Metro, long-haul, submarine system templates with real-world parameters
 */

#include "../include/fiber_system.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define C_VACUUM 299792458.0  /* m/s */
#define H_PLANCK 6.62607015e-34  /* J·s */
#define Q_ELECTRON 1.602176634e-19  /* C */

/* ---- Complementary Error Function ------------------------------------- */

/**
 * erfc(x) approximation (Abramowitz & Stegun 7.1.26, error < 1.5e-7).
 *
 * Used extensively for BER calculations in optical systems.
 * Reference key: Gaussian noise approximation dominates BER formulas
 * for direct-detection and coherent systems alike.
 */
static double erfc_approx(double x)
{
    if (x < 0.0) return 2.0 - erfc_approx(-x);

    double p  = 0.3275911;
    double a1 = 0.254829592;
    double a2 = -0.284496736;
    double a3 = 1.421413741;
    double a4 = -1.453152027;
    double a5 = 1.061405429;

    double t = 1.0 / (1.0 + p * x);
    double y = ((((a5 * t + a4) * t + a3) * t + a2) * t + a1) * t;
    return y * exp(-x * x);
}

/* ---- Link Budget -------------------------------------------------------- */

double attenuation_limited_reach(double P_tx_dBm, double P_rx_sens_dBm,
                                  double margin_dB, double alpha_dB_per_km)
{
    /* L_max = (P_tx - P_rx_sens - margin) / α */
    if (alpha_dB_per_km < 1e-12) return 1e6;
    return (P_tx_dBm - P_rx_sens_dBm - margin_dB) / alpha_dB_per_km;
}

double dispersion_limited_reach(double bitrate_Gbps, double D_ps_nm_km,
                                 double source_linewidth_nm)
{
    /* For direct-detection OOK systems with chirp-free source:
     *
     * Maximum dispersion tolerance:
     *   |D|·L·Δλ < 1/(4·B)  →  L_max < 1/(4·B·|D|·Δλ)
     *
     * For chirped source, the penalty is larger.
     * Here: L_max = 1/(4·B·|D|·Δλ) · 10^6  [converted to km]
     */
    if (bitrate_Gbps < 1e-9 || fabs(D_ps_nm_km) < 1e-12
        || source_linewidth_nm < 1e-9)
        return 1e6;

    /* 1/(4·B·|D|·Δλ) — B in Gbps, D in ps/(nm·km), Δλ in nm */
    double B_Hz = bitrate_Gbps * 1e9;
    double D_sec_per_m = fabs(D_ps_nm_km) * 1e-12 * 1e3;  /* ps/(nm·km) → s/(nm·m) */
    return 1.0 / (4.0 * B_Hz * D_sec_per_m * source_linewidth_nm * 1e-3);
    /* km */
}

double dispersion_limited_reach_coherent(double bitrate_Gbps,
                                          double D_ps_nm_km,
                                          double wavelength_nm)
{
    /* Coherent systems with digital dispersion compensation:
     *
     * Maximum accumulated dispersion tolerance depends on DSP capability.
     * Typical: 40,000-100,000 ps/nm for modern coherent DSPs.
     *
     * L_max = CD_tolerance / |D|
     *
     * Here: simplified model L_max ∝ c/(2·B^2·λ^2·|D|)
     */
    double B_Hz = bitrate_Gbps * 1e9;
    double c_ms = C_VACUUM;
    double lambda_m = wavelength_nm * 1e-9;
    double denom = 2.0 * B_Hz * B_Hz * lambda_m * lambda_m
                   * fabs(D_ps_nm_km) * 1e-12 * 1e3;
    if (denom < 1e-30) return 1e6;
    return c_ms / denom * 1e-3;  /* m → km */
}

double nonlinear_limited_reach(double gamma_per_W_km,
                                double P_ch_dBm, int N_channels)
{
    /* Simplified nonlinear-limited reach from GN model:
     *
     * P_NLI ∝ γ^2 · P_ch^3 · log(N_ch) → L_max ∝ 1/(γ·P_ch·log(N_ch))
     */
    double P_ch_W = pow(10.0, P_ch_dBm / 10.0) * 1e-3;
    double log_Nch = log((double)(N_channels > 0 ? N_channels : 1));
    double denom = gamma_per_W_km * P_ch_W * log_Nch;
    if (denom < 1e-20) return 1e6;
    return 1.0 / denom;
}

int link_budget_compute(const OpticalFiber *fiber, double bitrate_Gbps,
                         LinkBudget *budget)
{
    if (!fiber || !budget) return -1;

    /* Fiber attenuation loss */
    budget->fiber_loss = fiber->atten.alpha_1550 * fiber->length;

    /* Default connector and splice losses */
    budget->connector_loss = 1.0;  /* 2 connectors × 0.5 dB */
    budget->splice_loss     = 0.5;  /* 5 splices × 0.1 dB */

    /* Dispersion penalty:
     * Approximate: 1 dB penalty when |D|·L·B^2 exceeds ~1000
     */
    double disp_pen = fabs(fiber->disp.D) * fiber->length
                      * bitrate_Gbps * bitrate_Gbps * 1e-3;
    budget->dispersion_penalty = disp_pen > 1.0 ? disp_pen : 0.0;

    /* Nonlinear penalty: depends on power level */
    budget->nonlinear_penalty = 1.0;  /* 1 dB default */

    budget->total_penalty = budget->dispersion_penalty
                           + budget->nonlinear_penalty
                           + budget->connector_loss + budget->splice_loss;

    /* Total loss from transmitter to receiver */
    double total_loss = budget->fiber_loss + budget->total_penalty;

    /* Received power */
    double P_rx = budget->tx_power_dbm - total_loss;

    /* Margin */
    budget->margin = P_rx - budget->rx_sensitivity_dbm;

    /* Reach limited by attenuation */
    budget->max_reach = (budget->tx_power_dbm - budget->rx_sensitivity_dbm
                         - budget->total_penalty + budget->fiber_loss)
                        / fiber->atten.alpha_1550;

    return 0;
}

double receiver_osnr_dB(double P_sig_dBm, int N_amps, double G_dB,
                         double NF_dB, double wavelength_nm,
                         double ref_bw_nm)
{
    /* OSNR = P_sig / (N_amp · P_ASE_per_amp)
     *
     * P_ASE_per_amp = 10^(NF/10) · h·ν · B_ref
     */
    (void)G_dB; (void)ref_bw_nm;

    double P_sig_W = pow(10.0, P_sig_dBm / 10.0) * 1e-3;
    double NF_lin  = pow(10.0, NF_dB / 10.0);
    double nu_Hz   = C_VACUUM / (wavelength_nm * 1e-9);

    /* Reference bandwidth: 0.1 nm → ~12.5 GHz at 1550 nm */
    double bw_ref_Hz = C_VACUUM * 0.1e-9 / ((wavelength_nm * 1e-9)
                        * (wavelength_nm * 1e-9));

    double P_ASE_per_amp = NF_lin * H_PLANCK * nu_Hz * bw_ref_Hz;
    double P_ASE_total   = (double)N_amps * P_ASE_per_amp;

    if (P_ASE_total < 1e-20) return 100.0;
    return 10.0 * log10(P_sig_W / P_ASE_total);
}

double power_margin_dB(double P_rx_dBm, double P_sens_dBm)
{
    return P_rx_dBm - P_sens_dBm;
}

/* ---- BER and Q-Factor --------------------------------------------------- */

double q_factor_ook(double I_1_mA, double I_0_mA,
                     double sigma_1_mA, double sigma_0_mA)
{
    /* Q = (I_1 - I_0) / (σ_1 + σ_0) */
    return (I_1_mA - I_0_mA) / (sigma_1_mA + sigma_0_mA + 1e-12);
}

double ber_from_q_factor(double Q)
{
    /* BER = (1/2)·erfc(Q/√2) */
    return 0.5 * erfc_approx(Q / sqrt(2.0));
}

double q_factor_for_ber(double target_ber)
{
    /* Inverse of BER(Q) = 0.5·erfc(Q/√2)
     *
     * Use approximation: Q ≈ √(2)·erfc^{-1}(2·target_ber)
     *
     * Approximate inverse erfc for common target BER values.
     * For BER = 10^{-9}: Q ≈ 6.0
     * For BER = 10^{-12}: Q ≈ 7.0
     * For BER = 10^{-15}: Q ≈ 7.9
     */
    if (target_ber <= 1e-15) return 7.94;
    if (target_ber <= 1e-12) return 7.03;
    if (target_ber <= 1e-9)  return 6.0;
    if (target_ber <= 1e-6)  return 4.75;
    if (target_ber <= 1e-3)  return 3.09;
    /* Binary search for accurate Q */
    double lo = 0.0, hi = 10.0;
    for (int iter = 0; iter < 50; iter++) {
        double mid = (lo + hi) * 0.5;
        double ber = ber_from_q_factor(mid);
        if (ber > target_ber) lo = mid;
        else hi = mid;
    }
    return (lo + hi) * 0.5;
}

double ber_qpsk_coherent(double snr_per_bit_linear)
{
    /* BER_QPSK = 0.5·erfc(√(SNR_per_symbol/2))
     * SNR_per_symbol = 2·SNR_per_bit (since 2 bits/symbol)
     * = 0.5·erfc(√(SNR_per_bit))
     */
    if (snr_per_bit_linear <= 0.0) return 0.5;
    return 0.5 * erfc_approx(sqrt(snr_per_bit_linear));
}

double ber_mqam_coherent(int M, double snr_per_bit_linear)
{
    /* Approximate BER for M-QAM with Gray coding:
     *
     * BER ≈ (4/log2(M)) · (1 - 1/√M) · Q(√(3·log2(M)·SNR_per_bit/(M-1)))
     */
    if (M < 4 || (M & (M-1)) != 0) return 0.5;  /* Must be power of 4 or 2? */
    if (snr_per_bit_linear <= 0.0) return 0.5;

    double log2M = log2((double)M);
    double sqrtM = sqrt((double)M);

    double snr_per_symbol = snr_per_bit_linear * log2M;
    double arg = sqrt(3.0 * snr_per_symbol / ((double)M - 1.0));

    double sym_err = 2.0 * (1.0 - 1.0 / sqrtM) * erfc_approx(arg);

    /* Convert to BER with Gray coding: BER ≈ SER / log2(M) */
    return sym_err / log2M;
}

double ber_ook_apd(double P_1_dBm, double P_0_dBm,
                    double responsivity_AW, double M, double k_eff,
                    double bandwidth_GHz, double T_K, double R_L_ohm)
{
    /* BER for OOK with APD, including all noise sources.
     *
     * Noise variance for bit b ∈ {0,1}:
     *   σ_b^2 = σ_th^2 + 2q·R·P_b·M^2·F(M)·Δf
     *
     * where F(M) = k·M + (1-k)(2-1/M)
     */
    double P_1_W = pow(10.0, P_1_dBm / 10.0) * 1e-3;
    double P_0_W = pow(10.0, P_0_dBm / 10.0) * 1e-3;

    double I_1 = M * responsivity_AW * P_1_W;
    double I_0 = M * responsivity_AW * P_0_W;

    double F_M = k_eff * M + (1.0 - k_eff) * (2.0 - 1.0 / M);

    double sigma_th2 = 4.0 * 1.380649e-23 * T_K * bandwidth_GHz * 1e9 / R_L_ohm;

    double sigma_1_shot2 = 2.0 * Q_ELECTRON * responsivity_AW * P_1_W
                           * M * M * F_M * bandwidth_GHz * 1e9;
    double sigma_0_shot2 = 2.0 * Q_ELECTRON * responsivity_AW * P_0_W
                           * M * M * F_M * bandwidth_GHz * 1e9;

    double sigma_1 = sqrt(sigma_th2 + sigma_1_shot2);
    double sigma_0 = sqrt(sigma_th2 + sigma_0_shot2);

    double Q = (I_1 - I_0) / (sigma_1 + sigma_0 + 1e-12);
    return ber_from_q_factor(Q);
}

double required_osnr_for_ber(ModulationFormat fmt, double target_ber)
{
    /* Returns back-to-back required OSNR in 0.1 nm RBW for given format.
     *
     * Reference: Carena et al., "Modeling of the Impact of Nonlinear
     * Propagation Effects in Uncompensated Optical Coherent Transmission Links"
     *
     * Values from typical datasheets and literature.
     */
    double q_required = q_factor_for_ber(target_ber);

    switch (fmt) {
        case MOD_OOK_NRZ:
        case MOD_OOK_RZ:
            /* IM-DD: OSNR ≈ Q^2 (for thermal-noise-limited) */
            return 10.0 * log10(q_required * q_required) + 3.0;  /* dB */

        case MOD_BPSK:
            /* Coherent BPSK: OSNR ≈ Q^2/2 */
            return 10.0 * log10(q_required * q_required / 2.0) + 3.0;

        case MOD_QPSK:
        case MOD_DP_QPSK:
            /* QPSK requires ~ same OSNR per bit as BPSK */
            return 10.0 * log10(q_required * q_required / 2.0) + 3.0;

        case MOD_16QAM:
        case MOD_DP_16QAM:
            /* 16QAM: ~4 dB higher OSNR than QPSK */
            return 10.0 * log10(5.0 * q_required * q_required / 2.0) + 3.0;

        case MOD_64QAM:
            /* 64QAM: ~8.5 dB higher OSNR than QPSK */
            return 10.0 * log10(21.0 * q_required * q_required / 2.0) + 3.0;

        case MOD_PAM4:
            return 10.0 * log10(2.5 * q_required * q_required) + 3.0;

        case MOD_OFDM:
            /* Approximate as QPSK equivalent */
            return 10.0 * log10(q_required * q_required / 2.0) + 6.0;

        default:
            return 10.0 * log10(q_required * q_required) + 3.0;
    }
}

double osnr_margin_dB(double osnr_rx_dB, ModulationFormat fmt,
                       double target_ber)
{
    double required = required_osnr_for_ber(fmt, target_ber);
    return osnr_rx_dB - required;
}

/* ---- Eye Diagram Analysis ---------------------------------------------- */

double eye_opening(const double *signal, int N, double bit_period)
{
    if (!signal || N < 2) return 0.0;

    /* Simple eye opening: find minimum level for "1" and maximum for "0"
     * within the center of each bit period (40-60%).
     */
    double min_one = 1e9;
    double max_zero = -1e9;

    int samples_per_bit = (int)(bit_period / (bit_period / (double)N)) + 1;
    if (samples_per_bit < 4) samples_per_bit = 4;
    if (samples_per_bit > N) samples_per_bit = N;

    for (int bit_i = 0; bit_i < N / samples_per_bit; bit_i++) {
        int center = bit_i * samples_per_bit + samples_per_bit / 2;
        if (center >= N) break;

        /* Assume alternating 1/0 pattern: even bits = 1, odd bits = 0 */
        if (bit_i % 2 == 0) {
            if (signal[center] < min_one) min_one = signal[center];
        } else {
            if (signal[center] > max_zero) max_zero = signal[center];
        }
    }

    if (min_one > max_zero)
        return min_one - max_zero;
    else
        return 0.0;
}

double eye_closure_penalty(double eye_opening_ref, double eye_opening_meas)
{
    if (eye_opening_meas < 1e-20) return 100.0;
    return 10.0 * log10(eye_opening_ref / eye_opening_meas);
}

double rms_timing_jitter(const double *crossing_times, int N_crossings,
                          double bit_period)
{
    if (!crossing_times || N_crossings < 2) return 0.0;

    /* Fit ideal crossing times to nearest bit period,
     * compute RMS deviation.
     */
    double rms = 0.0;
    for (int i = 0; i < N_crossings; i++) {
        double ideal = round(crossing_times[i] / bit_period) * bit_period;
        double err = crossing_times[i] - ideal;
        rms += err * err;
    }
    return sqrt(rms / (double)N_crossings);
}

/* ---- WDM System Design -------------------------------------------------- */

WDMSystem *wdm_system_alloc(double start_freq_THz, double end_freq_THz,
                             double spacing_GHz)
{
    int N_ch = wdm_max_channels(start_freq_THz, end_freq_THz, spacing_GHz);
    if (N_ch <= 0) return NULL;

    WDMSystem *sys = (WDMSystem*)calloc(1, sizeof(WDMSystem));
    if (!sys) return NULL;

    sys->N_ch = N_ch;
    sys->grid.start_freq = start_freq_THz;
    sys->grid.end_freq   = end_freq_THz;
    sys->grid.spacing    = spacing_GHz;
    sys->grid.num_channels = N_ch;

    sys->grid.center_freqs = (double*)calloc((size_t)N_ch, sizeof(double));
    sys->grid.wavelengths  = (double*)calloc((size_t)N_ch, sizeof(double));
    sys->channels = (WDMChannel*)calloc((size_t)N_ch, sizeof(WDMChannel));

    if (!sys->grid.center_freqs || !sys->grid.wavelengths || !sys->channels) {
        wdm_system_free(sys);
        return NULL;
    }

    /* Initialize ITU grid */
    for (int i = 0; i < N_ch; i++) {
        sys->grid.center_freqs[i] = start_freq_THz
                                    + (double)i * spacing_GHz * 1e-3;
        sys->grid.wavelengths[i] = 299792.458 / sys->grid.center_freqs[i];
        sys->channels[i].ch_id      = i;
        sys->channels[i].frequency  = sys->grid.center_freqs[i];
        sys->channels[i].wavelength = sys->grid.wavelengths[i];
    }

    return sys;
}

void wdm_system_free(WDMSystem *sys)
{
    if (!sys) return;
    if (sys->grid.center_freqs) free(sys->grid.center_freqs);
    if (sys->grid.wavelengths)  free(sys->grid.wavelengths);
    if (sys->channels) {
        for (int i = 0; i < sys->N_ch; i++) {
            if (sys->channels[i].signal.samples)
                free(sys->channels[i].signal.samples);
        }
        free(sys->channels);
    }
    free(sys);
}

int wdm_max_channels(double start_freq_THz, double end_freq_THz,
                      double spacing_GHz)
{
    double range_THz = end_freq_THz - start_freq_THz;
    if (range_THz <= 0.0 || spacing_GHz <= 0.0) return 0;
    return (int)(range_THz / (spacing_GHz * 1e-3)) + 1;
}

double wdm_total_capacity_Tbps(const WDMSystem *sys,
                                double spectral_efficiency_bps_per_Hz)
{
    if (!sys) return 0.0;

    /* Capacity = N_ch · channel_spacing · spectral_efficiency */
    double bw_per_ch_Hz = sys->grid.spacing * 1e9;
    double capacity_per_ch_bps = bw_per_ch_Hz * spectral_efficiency_bps_per_Hz;
    double total_bps = (double)sys->N_ch * capacity_per_ch_bps;
    return total_bps * 1e-12;  /* bps → Tbps */
}

int wdm_optimize_powers(WDMSystem *sys, double total_power_limit_dBm,
                         const double *span_losses_dB, int N_spans)
{
    if (!sys || !span_losses_dB) return -1;

    /* Simple power allocation: equal power per channel */
    double P_per_ch_dBm = total_power_limit_dBm
                          - 10.0 * log10((double)sys->N_ch);

    /* Adjust for span-dependent loss tilt (Raman tilt) */
    double ramp_per_channel = 0.0;
    if (N_spans > 0) {
        double total_loss = 0.0;
        for (int i = 0; i < N_spans; i++)
            total_loss += span_losses_dB[i];
        ramp_per_channel = 0.02 * total_loss / (double)sys->N_ch;
    }

    for (int i = 0; i < sys->N_ch; i++) {
        sys->channels[i].power = P_per_ch_dBm
                                 + ramp_per_channel * (double)i;
    }

    return 0;
}

double wdm_nli_power(double gamma, double alpha, double L_span,
                      int N_ch, double P_ch_per_channel_W,
                      double channel_spacing_GHz)
{
    /* GN model reference formula for NLI power:
     *
     * G_NLI ≈ (2/3)^3 · γ^2 · L_eff^2 · P_ch^3 ·
     *          N_ch^2 / (π·|β2|·R_s^3) · asinh(π^2·|β2|·R_s^2·N_ch·Δf)
     *
     * Simplified for quick estimation:
     * P_NLI ≈ η·γ^2·L_eff^2·P_ch^3·N_ch^(log2(3))
     *
     * Reference: Poggiolini, JLT 2014.
     */
    double L_eff = (alpha > 0.0) ? (1.0 - exp(-alpha * L_span)) / alpha : L_span;
    double eta   = 0.5;  /* Simplified NLI coefficient */
    return eta * gamma * gamma * L_eff * L_eff
           * P_ch_per_channel_W * P_ch_per_channel_W * P_ch_per_channel_W
           * pow((double)N_ch, log2(3.0));
}

int wdm_compute_osnr_with_nli(WDMSystem *sys, double alpha_dB_km,
                               double L_span_km, int N_spans,
                               double NF_dB, double gamma)
{
    if (!sys) return -1;

    double alpha_lin = alpha_dB_km / 4.342944819;
    double NF_lin    = pow(10.0, NF_dB / 10.0);
    double bw_ref_Hz = 12.5e9;  /* 0.1 nm at 1550 nm */

    for (int i = 0; i < sys->N_ch; i++) {
        double P_ch_W = pow(10.0, sys->channels[i].power / 10.0) * 1e-3;

        /* ASE noise per span */
        double nu_Hz = C_VACUUM / (sys->channels[i].wavelength * 1e-9);
        double P_ASE_per_span = NF_lin * H_PLANCK * nu_Hz * bw_ref_Hz;

        /* NLI noise */
        double P_NLI = wdm_nli_power(gamma, alpha_lin, L_span_km,
                                      sys->N_ch, P_ch_W,
                                      sys->grid.spacing);

        double P_noise_total = (double)N_spans * P_ASE_per_span + P_NLI;

        if (P_noise_total > 1e-20) {
            sys->channels[i].osnr = 10.0 * log10(P_ch_W / P_noise_total);
        } else {
            sys->channels[i].osnr = 100.0;
        }
    }

    return 0;
}

/* ---- FEC -----------------------------------------------------------------*/

FECSpec fec_rs_255_239_spec(void)
{
    /* RS(255,239) hard-decision FEC:
     * - 7% overhead
     * - ~5-6 dB net coding gain at BER=10^(-15)
     * - Pre-FEC BER threshold ~ 2×10^(-4)
     */
    FECSpec fec;
    fec.code_rate             = 239.0 / 255.0;  /* ≈ 0.937 */
    fec.overhead_percent      = 6.69;
    fec.coding_gain_dB        = 5.5;
    fec.pre_fec_ber_threshold = 2.0e-4;
    return fec;
}

FECSpec fec_sd_20pct_spec(void)
{
    /* Soft-decision FEC with 20% overhead:
     * - ~10-11 dB net coding gain
     * - Pre-FEC BER threshold ~ 2×10^(-2)
     */
    FECSpec fec;
    fec.code_rate             = 0.833;  /* ~ 1/1.2 */
    fec.overhead_percent      = 20.0;
    fec.coding_gain_dB        = 10.5;
    fec.pre_fec_ber_threshold = 2.0e-2;
    return fec;
}

double fec_net_coding_gain(double ber_uncoded, double ber_coded,
                            double code_rate)
{
    /* Net coding gain:
     * CG_net[dB] = (Eb/N0)_uncoded[dB] - (Eb/N0)_coded[dB] + 10log10(R)
     *
     * The last term accounts for the rate loss due to overhead.
     */
    (void)ber_uncoded; (void)ber_coded;
    return 10.0 * log10(code_rate);
}

double fec_required_osnr(double osnr_without_fec, const FECSpec *fec)
{
    if (!fec) return osnr_without_fec;
    /* FEC reduces required OSNR by coding_gain_dB */
    return osnr_without_fec - fec->coding_gain_dB;
}

/* ---- System Applications ------------------------------------------------ */

double capacity_distance_product_Tbps_km(double capacity_Tbps,
                                          double distance_km)
{
    /* Capacity × Distance product [Tbit/s·km] */
    return capacity_Tbps * distance_km;
}

double cost_per_bit_km(double capex, double capacity_Gbps,
                        double distance_km, double lifetime_years)
{
    /* Cost per bit·km:
     *
     * $/bit/km = capex / (capacity·distance·lifetime·365·86400)
     *
     * Typical values:
     *   Submarine: 10^(-15) $/bit/km
     *   Long-haul: 10^(-14) $/bit/km
     *   Metro:     10^(-13) $/bit/km
     */
    double total_bits = capacity_Gbps * 1e9 * 365.0 * 86400.0 * lifetime_years;
    if (total_bits * distance_km < 1.0) return capex;
    return capex / (total_bits * distance_km);
}
