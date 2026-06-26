/**
 * fiber_system.h — Optical Communication System Design APIs
 *
 * Link budget analysis, BER estimation, WDM system design,
 * power budgets, reach calculations, and performance monitoring.
 *
 * Reference: Agrawal, "Fiber-Optic Communication Systems" (5th Ed, 2021), Ch. 5-9
 *            ITU-T G.692, G.694.1, G.959.1
 *            Ramaswami et al., "Optical Networks: A Practical Perspective"
 *
 * L1: System metrics definitions (link budget, BER, OSNR, reach)
 * L2: Link budget methodology, WDM system architecture
 * L4: Shannon-Hartley theorem applied to optical channel
 * L6: Point-to-point WDM link design
 * L7: Metro/long-haul/submarine system applications
 */

#ifndef FIBER_SYSTEM_H
#define FIBER_SYSTEM_H

#include "fiber_types.h"

/* ========================================================================
 * L1-L2: Link Budget Analysis
 * ======================================================================== */

/**
 * Compute maximum reach limited by attenuation.
 *
 * L_max = (P_tx - P_rx_sens - margin) / α
 */
double attenuation_limited_reach(double P_tx_dBm, double P_rx_sens_dBm,
                                  double margin_dB, double alpha_dB_per_km);

/**
 * Compute maximum reach limited by chromatic dispersion.
 *
 * For OOK/NRZ at 1550 nm over SMF:
 *   L_max ≈ 1 / (B^2 · |D| · 10^6)
 * where B is bit rate [Gbit/s], D is dispersion [ps/(nm·km)]
 */
double dispersion_limited_reach(double bitrate_Gbps, double D_ps_nm_km,
                                 double source_linewidth_nm);

/**
 * Compute dispersion-limited reach for coherent systems
 * with digital dispersion compensation.
 *
 * L_max ≈ c / (2 · B^2 · λ^2 · |D|)
 */
double dispersion_limited_reach_coherent(double bitrate_Gbps,
                                          double D_ps_nm_km,
                                          double wavelength_nm);

/**
 * Compute nonlinear-limited reach (Gaussian noise model).
 *
 * L_nl ∝ 1 / (γ · P_ch · log(N_ch))
 */
double nonlinear_limited_reach(double gamma_per_W_km,
                                double P_ch_dBm, int N_channels);

/**
 * Full link budget calculation.
 *
 * Power budget: P_rx = P_tx - α·L - N_conn·L_conn - N_splice·L_splice
 * Rise-time budget: t_sys^2 = t_tx^2 + t_fiber^2 + t_rx^2
 */
int link_budget_compute(const OpticalFiber *fiber, double bitrate_Gbps,
                         LinkBudget *budget);

/**
 * Compute OSNR at receiver.
 *
 * OSNR = P_sig / P_ASE = P_sig / (N_amp · n_sp · h · ν · (G-1) · B_opt)
 */
double receiver_osnr_dB(double P_sig_dBm, int N_amps, double G_dB,
                         double NF_dB, double wavelength_nm,
                         double ref_bw_nm);

/**
 * Power margin: difference between received power and sensitivity
 */
double power_margin_dB(double P_rx_dBm, double P_sens_dBm);

/* ========================================================================
 * L1-L2: BER and Q-Factor
 * ======================================================================== */

/**
 * Q-factor for OOK/ASK direct detection:
 *
 * Q = (I_1 - I_0) / (σ_1 + σ_0)
 *
 * where I_1, I_0 are photocurrents for bits 1 and 0,
 * σ_1, σ_0 are noise standard deviations.
 *
 * Assumes Gaussian noise statistics.
 */
double q_factor_ook(double I_1_mA, double I_0_mA,
                     double sigma_1_mA, double sigma_0_mA);

/**
 * BER from Q-factor (Gaussian approximation):
 *
 * BER = (1/2) · erfc(Q / √2) ≈ exp(-Q^2/2) / (Q·√(2π))
 *
 * Reference: Agrawal §5.4
 */
double ber_from_q_factor(double Q);

/**
 * Q-factor required for target BER:
 *
 * BER = 10^(-9) → Q ≈ 6.0
 * BER = 10^(-12) → Q ≈ 7.0
 */
double q_factor_for_ber(double target_ber);

/**
 * BER for QPSK with coherent detection:
 *
 * BER = (1/2)·erfc(√(SNR/2))
 * SNR = 2·R^2·P_sig·P_LO / (σ_shot^2 + σ_th^2 + σ_beat^2)
 */
double ber_qpsk_coherent(double snr_per_bit_linear);

/**
 * BER for M-QAM with coherent detection:
 *
 * BER ≈ (4/log2(M)) · (1 - 1/sqrt(M)) · Q(√(3·log2(M)·SNR/(M-1)))
 */
double ber_mqam_coherent(int M, double snr_per_bit_linear);

/**
 * BER for OOK with APD receiver:
 *
 * Includes shot noise, thermal noise, APD multiplication noise.
 */
double ber_ook_apd(double P_1_dBm, double P_0_dBm,
                    double responsivity_AW, double M, double k_eff,
                    double bandwidth_GHz, double T_K, double R_L_ohm);

/**
 * Required OSNR for target BER (back-to-back).
 *
 * Maps modulation formats to theoretical sensitivity.
 */
double required_osnr_for_ber(ModulationFormat fmt, double target_ber);

/**
 * Optical SNR margin: OSNR_rx - OSNR_required
 */
double osnr_margin_dB(double osnr_rx_dB, ModulationFormat fmt,
                       double target_ber);

/* ========================================================================
 * L1-L2: Eye Diagram Analysis
 * ======================================================================== */

/**
 * Eye opening: difference between minimum "1" level and maximum "0" level
 */
double eye_opening(const double *signal, int N, double bit_period);

/**
 * Eye closure penalty: 10·log10(Eye_opening_ref / Eye_opening_meas)
 */
double eye_closure_penalty(double eye_opening_ref, double eye_opening_meas);

/**
 * Timing jitter: RMS deviation from ideal sampling instant
 */
double rms_timing_jitter(const double *crossing_times, int N_crossings,
                          double bit_period);

/* ========================================================================
 * L6: WDM System Design
 * ======================================================================== */

/**
 * Initialize WDM grid per ITU-T G.694.1.
 *
 * C-band: 191.0 - 196.1 THz, 50/100 GHz spacing
 * L-band: 186.0 - 191.0 THz
 */
WDMSystem *wdm_system_alloc(double start_freq_THz, double end_freq_THz,
                             double spacing_GHz);

void wdm_system_free(WDMSystem *sys);

/** Compute total WDM system capacity */
double wdm_total_capacity_Tbps(const WDMSystem *sys,
                                double spectral_efficiency_bps_per_Hz);

/** Compute maximum number of WDM channels in a given band */
int wdm_max_channels(double start_freq_THz, double end_freq_THz,
                      double spacing_GHz);

/** Assign launch powers to optimize OSNR uniformity */
int wdm_optimize_powers(WDMSystem *sys, double total_power_limit_dBm,
                         const double *span_losses_dB, int N_spans);

/**
 * Compute nonlinear interference (NLI) in WDM system
 * using the Gaussian Noise (GN) model.
 *
 * G_NLI(f) = (16/27)·γ^2·Leff^2 · ∫∫|G(f1)|^2·|G(f2)|^2·
 *            G(f3)·G*(f1+f2-f) df1 df2
 *
 * Simplified closed-form from Poggiolini et al.
 */
double wdm_nli_power(double gamma, double alpha, double L_span,
                      int N_ch, double P_ch_per_channel_W,
                      double channel_spacing_GHz);

/** Compute OSNR including NLI for each WDM channel */
int wdm_compute_osnr_with_nli(WDMSystem *sys, double alpha_dB_km,
                               double L_span_km, int N_spans,
                               double NF_dB, double gamma);

/* ========================================================================
 * L6: Forward Error Correction
 * ======================================================================== */

/**
 * FEC coding gain: reduction in required OSNR at target BER.
 *
 * Typical FEC (HD-FEC, 7% OH): ~5-7 dB gain
 * SD-FEC (20% OH): ~10-11 dB gain
 */
typedef struct {
    double code_rate;      /**< R = k/n */
    double overhead_percent; /**< (n-k)/k * 100% */
    double coding_gain_dB; /**< Net coding gain */
    double pre_fec_ber_threshold; /**< Input BER for target output BER */
} FECSpec;

/** FEC net coding gain: CG = (E_b/N0)_uncoded - (E_b/N0)_coded + 10*log10(R) */
double fec_net_coding_gain(double ber_uncoded, double ber_coded,
                            double code_rate);

/** Hard-decision FEC (Reed-Solomon RS(255,239)) specification */
FECSpec fec_rs_255_239_spec(void);

/** Soft-decision FEC specification */
FECSpec fec_sd_20pct_spec(void);

/** Apply FEC gain to required OSNR */
double fec_required_osnr(double osnr_without_fec, const FECSpec *fec);

/* ========================================================================
 * L7: System Application Templates
 * ======================================================================== */

/**
 * Metro WDM link (80 km, 8-40 channels).
 *
 * Components: SMF-28, EDFA every 80km, 50 GHz grid, DP-QPSK
 * Reach: ~600 km without regeneration
 */
typedef struct {
    double span_length_km;     /**< 80 km typical */
    int N_spans;               /**< Number of amplified spans */
    double channel_spacing_GHz; /**< 50 GHz */
    int N_channels;
    ModulationFormat mod_fmt;
    double bitrate_per_channel_Gbps;
    FECSpec fec;
} MetroLinkSpec;

/** Long-haul WDM link (800-3000 km) */
typedef struct {
    double span_length_km;     /**< 80-100 km */
    int N_spans;
    double channel_spacing_GHz; /**< 50 GHz */
    int N_channels;
    ModulationFormat mod_fmt;
    double bitrate_per_channel_Gbps;
    FECSpec fec;
    int use_raman_amplification;
    int use_dispersion_management;
} LongHaulLinkSpec;

/** Submarine cable system (>3000 km) */
typedef struct {
    double span_length_km;     /**< 50-70 km */
    int N_spans;
    double channel_spacing_GHz; /**< 33 GHz */
    int N_channels;
    ModulationFormat mod_fmt;
    double bitrate_per_channel_Gbps;
    FECSpec fec;
    int use_remote_optically_pumped_amplifier;
} SubmarineLinkSpec;

/** Compute achievable capacity-distance product */
double capacity_distance_product_Tbps_km(double capacity_Tbps,
                                          double distance_km);

/** Estimate total system cost per bit·km */
double cost_per_bit_km(double capex, double capacity_Gbps,
                        double distance_km, double lifetime_years);

#endif /* FIBER_SYSTEM_H */
