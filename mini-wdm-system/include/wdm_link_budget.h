/**
 * wdm_link_budget.h — WDM Link Budget, OSNR, and Transmission Performance (L3, L4, L6)
 *
 * Computes the end-to-end power budget, optical signal-to-noise ratio (OSNR),
 * bit-error rate (BER), Q-factor, and maximum reach for WDM transmission
 * systems.
 *
 * Core relationships:
 *   OSNR (dB) = P_sig(dBm) - P_ASE(dBm) - 10*log10(B_ref/B_noise)
 *   Q(dB)     = 20*log10(√2 * erfc⁻¹(2*BER))
 *   Q_linear  ≈ √(OSNR_linear * B_ref / B_elec)   for ASE-limited systems
 *   BER       = 0.5 * erfc(Q/√2)
 *
 * References:
 *   - Agrawal, "Fiber-Optic Communication Systems", 5th ed. (2021), Ch. 8-10
 *   - ITU-T G.Sup39, "Optical system design and engineering"
 *   - ITU-T G.692, "Optical interfaces for multichannel systems"
 *   - Forghieri et al., "Fiber Nonlinearities and Their Impact on
 *     Transmission Systems", in Optical Fiber Telecommunications IIIA (1997)
 */

#ifndef WDM_LINK_BUDGET_H
#define WDM_LINK_BUDGET_H

#include "wdm_types.h"
#include <stdint.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * Physical Constants (L1)
 * ========================================================================= */

/** Planck constant (J·s) */
#define WDM_H_PLANCK   6.62607015e-34

/** Photon energy at a given frequency ν: E = hν */
#define WDM_PHOTON_ENERGY(freq_hz)  (WDM_H_PLANCK * (freq_hz))

/* =========================================================================
 * Power Budget (L3, L6)
 * ========================================================================= */

/**
 * Compute the total end-to-end fiber loss for a WDM link.
 *
 * Total Loss (dB) = fiber_length(km) * attenuation(dB/km)
 *                  + splice_loss(dB/splice) * num_splices
 *                  + connector_loss(dB/conn) * num_connectors
 *                  + mux_loss(dB) + demux_loss(dB)
 *
 * This is the standard "power budget" calculation that determines
 * whether the signal can be detected at the receiver.
 *
 * @param fiber_length_km    Total fiber length (km)
 * @param attenuation_db_km  Fiber attenuation coefficient (dB/km)
 * @param num_splices        Number of fusion splices
 * @param splice_loss_db     Loss per splice (dB)
 * @param num_connectors     Number of connector pairs
 * @param connector_loss_db  Loss per connector pair (dB)
 * @param mux_loss_db        Multiplexer insertion loss (dB)
 * @param demux_loss_db      Demultiplexer insertion loss (dB)
 * @return Total passive loss (dB)
 */
double wdm_total_passive_loss(double fiber_length_km,
                               double attenuation_db_km,
                               int num_splices, double splice_loss_db,
                               int num_connectors, double connector_loss_db,
                               double mux_loss_db, double demux_loss_db);

/**
 * Compute the per-span optical amplifier gain needed for transparency.
 *
 * Gain (dB) = span_loss(dB)  — for transparent (loss-less) spans.
 *
 * @param span_length_km     Length per amplified span (km)
 * @param attenuation_db_km  Fiber attenuation (dB/km)
 * @return Required amplifier gain per span (dB)
 */
double wdm_required_amplifier_gain(double span_length_km,
                                    double attenuation_db_km);

/**
 * Compute the received power per channel after N amplified spans.
 *
 * P_rx(dBm) = P_tx(dBm) - N*span_loss(dB) + N*amp_gain(dB)
 *            - mux_loss(dB) - demux_loss(dB)
 *
 * For transparently amplified spans (gain = span loss):
 * P_rx(dBm) = P_tx(dBm) - mux_loss(dB) - demux_loss(dB)
 *
 * @param tx_power_dbm    Launch power per channel (dBm)
 * @param num_spans       Number of amplified spans
 * @param span_loss_db    Loss per span (dB)
 * @param amp_gain_db     Amplifier gain per span (dB)
 * @param mux_loss_db     Mux loss (dB)
 * @param demux_loss_db   Demux loss (dB)
 * @return Received power per channel (dBm)
 */
double wdm_received_power(double tx_power_dbm,
                           int num_spans,
                           double span_loss_db,
                           double amp_gain_db,
                           double mux_loss_db,
                           double demux_loss_db);

/* =========================================================================
 * OSNR Computation (L3, L4)
 * ========================================================================= */

/**
 * Compute the amplified spontaneous emission (ASE) noise power
 * from a single optical amplifier.
 *
 * P_ASE = 2 * n_sp * h * ν * (G - 1) * B_ref
 *
 * where n_sp is the spontaneous emission factor (≥1),
 * related to noise figure by NF = 2*n_sp (ideal) or
 * n_sp = NF(dB)/2 in linear units.
 *
 * The factor 2 accounts for two polarization modes.
 *
 * @param gain_linear       Amplifier gain (linear, not dB)
 * @param noise_figure_db   Amplifier noise figure (dB)
 * @param center_freq_hz    Center frequency (Hz)
 * @param ref_bw_hz         Reference bandwidth for noise measurement (Hz)
 * @return ASE noise power in linear units (W)
 */
double wdm_ase_noise_power(double gain_linear, double noise_figure_db,
                            double center_freq_hz, double ref_bw_hz);

/**
 * Compute the end-to-end OSNR for a multi-span WDM link.
 *
 * For identical spans (gain exactly compensates loss):
 *   OSNR_linear = P_tx / (N * P_ASE_per_span)
 *   OSNR_db     = 10*log10(OSNR_linear)
 *
 * More generally (OSNR in dB):
 *   OSNR_dB = 58 + P_tx_dBm - NF_dB - 10*log10(N) - α*L_span_dB
 *
 * (the "58 rule": 10*log10(h*ν*B_ref) ≈ -58 dBm for B_ref=12.5 GHz,
 *  λ=1550 nm)
 *
 * @param tx_power_dbm       Launch power per channel (dBm)
 * @param num_spans          Number of spans
 * @param span_loss_db       Loss per span (dB)
 * @param noise_figure_db    Amplifier noise figure (dB)
 * @param center_wl_nm       Center wavelength (nm)
 * @param ref_bw_ghz         Reference bandwidth (GHz), typically 12.5
 * @return OSNR (dB, referenced to B_ref)
 */
double wdm_osnr_multi_span(double tx_power_dbm,
                            int num_spans,
                            double span_loss_db,
                            double noise_figure_db,
                            double center_wl_nm,
                            double ref_bw_ghz);

/**
 * Compute OSNR from signal power and ASE noise power.
 *
 * OSNR_dB = P_sig_dBm - P_ASE_dBm
 *
 * where P_ASE_dBm is the noise power in the reference bandwidth.
 *
 * @param signal_power_dbm  Signal power (dBm)
 * @param ase_power_dbm     ASE noise power in reference BW (dBm)
 * @return OSNR (dB)
 */
double wdm_osnr_from_powers(double signal_power_dbm, double ase_power_dbm);

/**
 * Compute the required OSNR for a given BER target with modulation format.
 *
 * For OOK (On-Off Keying) with direct detection:
 *   Q = √2 * erfc⁻¹(2*BER)
 *   OSNR_req(dB) = 10*log10(Q² * B_elec / B_ref)
 *
 * For DPSK (Differential Phase-Shift Keying):
 *   OSNR_req(dB) ≈ OSNR_OOK - 3 dB  (3 dB sensitivity advantage)
 *
 * @param ber_target         Target BER
 * @param modulation_format  0=OOK, 1=DPSK, 2=QPSK, 3=16-QAM
 * @param symbol_rate_ghz    Symbol rate (Gbaud)
 * @param ref_bw_ghz         Reference bandwidth (GHz)
 * @return Required OSNR (dB/0.1nm or equivalently at ref_bw)
 */
double wdm_required_osnr(double ber_target, int modulation_format,
                          double symbol_rate_ghz, double ref_bw_ghz);

/* =========================================================================
 * BER and Q-Factor (L3, L4)
 * ========================================================================= */

/**
 * Compute the Q-factor from OSNR (ASE-noise limited, OOK).
 *
 * Q² ≈ 2 * OSNR_linear * B_ref / B_elec
 *
 * This is the standard relationship for optically pre-amplified
 * receivers with OOK modulation. Shot noise and thermal noise
 * are assumed negligible compared to signal-ASE beat noise.
 *
 * @param osnr_db         OSNR (dB, referenced to B_ref)
 * @param ref_bw_ghz      Reference bandwidth (GHz)
 * @param electrical_bw_ghz Electrical (receiver) bandwidth (GHz)
 * @return Q-factor (linear, not dB)
 */
double wdm_q_factor_from_osnr(double osnr_db, double ref_bw_ghz,
                               double electrical_bw_ghz);

/**
 * Compute BER from Q-factor.
 *
 * BER = 0.5 * erfc(Q / √2)  — for OOK with Gaussian noise statistics.
 *
 * Approximations:
 *   BER ≈ (1/√(2π)) * exp(-Q²/2) / Q   for Q > 3
 *   BER ≈ 10^(-Q²/4.44) / (Q*√(2π))   log-domain
 *
 * @param q_factor  Q-factor (linear)
 * @return BER estimate
 */
double wdm_ber_from_q_factor(double q_factor);

/**
 * Compute Q-factor from BER (inverse of above).
 *
 * Q = √2 * erfc⁻¹(2*BER)
 *
 * This uses a rational approximation for the inverse complementary
 * error function (Winitzki approximation).
 *
 * @param ber  Bit-error rate
 * @return Q-factor (linear)
 */
double wdm_q_factor_from_ber(double ber);

/**
 * Compute system penalty from nonlinear effects (Kerr nonlinearity).
 *
 * Nonlinear phase shift accumulated over N spans:
 *   φ_NL = γ * P_tx * L_eff * N
 *
 * where L_eff = (1 - exp(-α*L_span)) / α is the effective length.
 *
 * The nonlinear penalty (in dB) is approximately:
 *   Penalty_dB ≈ 10*log10(1 + (φ_NL/φ_threshold)²)
 *
 * @param tx_power_dbm     Launch power per channel (dBm)
 * @param num_spans        Number of spans
 * @param span_length_km   Length per span (km)
 * @param alpha_db_km      Attenuation coefficient (dB/km)
 * @param gamma_w_km       Nonlinear coefficient (1/W·km)
 * @param a_eff_um2        Effective area (μm²)
 * @return Nonlinear penalty (dB)
 */
double wdm_nonlinear_penalty(double tx_power_dbm,
                              int num_spans,
                              double span_length_km,
                              double alpha_db_km,
                              double gamma_w_km,
                              double a_eff_um2);

/* =========================================================================
 * Maximum Reach & Feasibility (L6)
 * ========================================================================= */

/**
 * Compute the maximum reachable distance for a WDM system.
 *
 * Given the receiver sensitivity, launch power, noise figure, and
 * required OSNR, estimate the maximum fiber distance.
 *
 * OSNR after N spans:
 *   OSNR_N(dB) = 58 + P_tx(dBm) - NF(dB) - α*L_span(dB) - 10*log10(N)
 *
 * Solve for total length L = N * L_span such that OSNR_N ≥ OSNR_required.
 *
 * @param tx_power_dbm        Launch power per channel (dBm)
 * @param noise_figure_db     Amplifier noise figure (dB)
 * @param attenuation_db_km   Fiber attenuation (dB/km)
 * @param span_length_km      Amplifier span length (km)
 * @param required_osnr_db    Required OSNR (dB)
 * @param center_wl_nm        Center wavelength (nm)
 * @param ref_bw_ghz          Reference bandwidth (GHz)
 * @return Maximum reachable total distance (km)
 */
double wdm_maximum_reach(double tx_power_dbm,
                          double noise_figure_db,
                          double attenuation_db_km,
                          double span_length_km,
                          double required_osnr_db,
                          double center_wl_nm,
                          double ref_bw_ghz);

/**
 * Full link budget calculation for a WDM system.
 *
 * Computes: total loss, received power, OSNR, Q-factor, BER,
 * power margin, and feasibility. This is the master link budget
 * function that integrates all sub-computations.
 *
 * @param config    System configuration
 * @param budget    [out] Computed link budget
 * @return WDM_OK on success
 */
int wdm_compute_link_budget(const wdm_system_config_t *config,
                             wdm_link_budget_t *budget);

/**
 * Check whether a link budget closes (system is feasible).
 *
 * A link is feasible if:
 *   1. Received power ≥ receiver sensitivity
 *   2. OSNR ≥ required OSNR for target BER
 *   3. Power margin ≥ 0
 *
 * @param budget  Computed link budget
 * @param min_osnr_db  Required minimum OSNR (dB)
 * @return true if link is feasible
 */
bool wdm_link_is_feasible(const wdm_link_budget_t *budget,
                           double min_osnr_db);

/* =========================================================================
 * WDM-Specific Penalties (L3, L6)
 * ========================================================================= */

/**
 * Compute the impairment penalty from four-wave mixing (FWM).
 *
 * In DWDM systems, FWM generates new frequency components at
 * f_ijk = f_i + f_j - f_k (i,j ≠ k). This causes crosstalk.
 *
 * FWM efficiency η depends on phase mismatch Δβ:
 *   η = α² / (α² + Δβ²) * [1 + 4*exp(-αL)*sin²(ΔβL/2)/(1-exp(-αL))²]
 *
 * The penalty scales with channel power³ and 1/spacing².
 *
 * @param tx_power_dbm        Power per channel (dBm)
 * @param num_channels        Number of channels
 * @param channel_spacing_ghz Channel spacing (GHz)
 * @param span_length_km      Span length (km)
 * @param attenuation_db_km   Fiber attenuation (dB/km)
 * @param dispersion_ps_nm_km Chromatic dispersion (ps/nm·km)
 * @param center_wl_nm        Center wavelength (nm)
 * @param a_eff_um2           Effective area (μm²)
 * @param n2_m2_W             Nonlinear refractive index (m²/W)
 * @return FWM penalty (dB)
 */
double wdm_fwm_penalty(double tx_power_dbm,
                        int num_channels,
                        double channel_spacing_ghz,
                        double span_length_km,
                        double attenuation_db_km,
                        double dispersion_ps_nm_km,
                        double center_wl_nm,
                        double a_eff_um2,
                        double n2_m2_W);

/**
 * Compute the dispersion penalty for a given residual dispersion.
 *
 * Penalty_dB ≈ 5 * (D_residual * L * Δλ / T_bit)²
 *
 * where D_residual is the uncompensated dispersion (ps/nm·km),
 * Δλ is the spectral width, and T_bit is the bit period.
 *
 * @param residual_dispersion_ps_nm Uncompensated dispersion (ps/nm)
 * @param spectral_width_nm         Signal spectral width (nm)
 * @param bit_rate_gbps             Data rate (Gbps)
 * @return Dispersion penalty (dB)
 */
double wdm_dispersion_penalty(double residual_dispersion_ps_nm,
                               double spectral_width_nm,
                               double bit_rate_gbps);

/**
 * Compute stimulated Raman scattering (SRS) tilt across WDM channels.
 *
 * SRS transfers power from shorter to longer wavelengths,
 * creating a tilt in the channel power spectrum.
 *
 * Tilt_dB ≈ 4.34 * (g_R * P_total * L_eff) / (2 * A_eff) * N_channels
 *
 * @param total_power_dbm     Total WDM power (dBm)
 * @param num_channels        Number of channels
 * @param channel_spacing_ghz Channel spacing (GHz)
 * @param span_length_km      Span length (km)
 * @param attenuation_db_km   Attenuation (dB/km)
 * @param a_eff_um2           Effective area (μm²)
 * @return SRS power tilt across all channels (dB)
 */
double wdm_srs_tilt(double total_power_dbm,
                     int num_channels,
                     double channel_spacing_ghz,
                     double span_length_km,
                     double attenuation_db_km,
                     double a_eff_um2);

#ifdef __cplusplus
}
#endif

#endif /* WDM_LINK_BUDGET_H */
