/**
 * fiber_nonlinear.h — Nonlinear Fiber Optics APIs
 *
 * Implementation of Kerr and stimulated scattering nonlinear effects
 * in optical fibers. These effects fundamentally limit the capacity
 * and reach of optical communication systems.
 *
 * Reference: Agrawal, "Nonlinear Fiber Optics" (6th Ed, 2019), Ch. 3-9
 *            Lin et al., "Nonlinear Fiber Optics" review
 *
 * L1 (Definitions): SPM, XPM, FWM, SRS, SBS definitions
 * L2 (Core Concepts): Nonlinear phase shift, modulation instability
 * L3 (Math Structures): Coupled NLSE, phase-matching conditions
 * L5 (Algorithms): Modulation instability gain spectrum, FWM efficiency
 * L6 (Canonical Problems): SPM spectral broadening, soliton fission
 */

#ifndef FIBER_NONLINEAR_H
#define FIBER_NONLINEAR_H

#include "fiber_types.h"

/* ========================================================================
 * L1-L2: Self-Phase Modulation (SPM)
 * ======================================================================== */

/**
 * SPM-induced nonlinear phase shift:
 *
 * φ_NL(z,T) = γ · P(0,T) · L_eff
 *
 * where L_eff = (1 - exp(-α·z))/α is the effective length.
 */
double spm_phase_shift(double gamma, double peak_power_W,
                        double effective_length_km);

/**
 * SPM-induced frequency chirp:
 *
 * δω(T) = -∂φ_NL/∂T = -γ · L_eff · ∂P(0,T)/∂T
 */
double spm_chirp(double gamma, double effective_length_km,
                  double dP_dt);

/**
 * Effective nonlinear length:
 * L_eff = (1 - exp(-α·L)) / α
 */
double effective_length(double alpha_per_km, double L_km);

/**
 * SPM-induced spectral broadening factor.
 *
 * For a Gaussian pulse with initial FWHM Δω0,
 * the broadened FWHM Δω ≈ Δω0 · (1 + 1.33·φ_max^2)^(1/2)
 */
double spm_spectral_broadening(double phi_max, double initial_bw_THz);

/**
 * Number of SPM-induced spectral peaks.
 *
 * M ≈ φ_max/π  (approximately)
 * where φ_max = γ · P0 · L_eff
 */
int spm_spectral_peaks(double phi_max);

/**
 * SPM-induced pulse compression factor.
 *
 * Under normal dispersion (β2>0) + SPM:
 * Minimal compression occurs.
 * Under anomalous dispersion (β2<0) + SPM:
 * Soliton effect compression factor ≈ 1/N
 */
double spm_compression_factor(double phi_max, double beta2,
                               double T0_ps);

/* ========================================================================
 * L1-L2: Cross-Phase Modulation (XPM)
 * ======================================================================== */

/**
 * XPM phase shift on channel i by channel j:
 *
 * φ_XPM_i = 2·γ_i·L_eff · P_j
 *
 * The factor of 2 arises because XPM from orthogonal polarization
 * is twice as effective as SPM.
 */
double xpm_phase_shift(double gamma, double effective_length_km,
                        double interferer_power_W);

/**
 * XPM-induced frequency shift due to walk-off:
 *
 * Δν = (γ/2π) · L_W · P_j · (1/vgi - 1/vgj)
 * where L_W = walk-off length
 */
double xpm_frequency_shift(double gamma, double walk_off_length_km,
                            double interferer_power_W,
                            double delta_beta1_ps_per_km);

/**
 * Walk-off length between two WDM channels:
 *
 * L_W = T0 / |β1(λi) - β1(λj)|
 *     ≈ T0 / (|D| · Δλ)
 */
double walkoff_length(double T0_ps, double D_ps_nm_km,
                       double wavelength_spacing_nm);

/* ========================================================================
 * L1-L2: Four-Wave Mixing (FWM)
 * ======================================================================== */

/**
 * FWM phase-matching condition.
 *
 * For degenerate FWM (ω_i = ω_j):
 *   Δβ = β(ω_s) + β(ω_i) - 2β(ω_p)
 *
 * For non-degenerate:
 *   Δβ = β(ω_s) + β(ω_i) - β(ω_p) - β(ω_q)
 *
 * Efficient FWM requires Δβ ≈ 0.
 */
double fwm_phase_mismatch(double beta_s, double beta_i,
                           double beta_p, int is_degenerate);

/** Phase mismatch from dispersion parameters */
double fwm_phase_mismatch_from_dispersion(double beta2, double beta3,
                                           double delta_f1_THz,
                                           double delta_f2_THz);

/**
 * FWM efficiency:
 *
 * η = α^2/(α^2 + Δβ^2) · [1 + 4·exp(-α·L)·sin^2(Δβ·L/2)/(1-exp(-α·L))^2]
 */
double fwm_efficiency(double alpha_per_km, double L_km,
                       double delta_beta);

/**
 * FWM generated power (degenerate case):
 *
 * P_FWM(L) = η · (γ · L_eff)^2 · P_p^2 · P_s · exp(-α·L)
 */
double fwm_power_degenerate(double gamma, double L_eff_km,
                             double alpha_per_km, double L_km,
                             double eta, double P_pump_W,
                             double P_signal_W);

/**
 * FWM crosstalk in WDM systems:
 *
 * XT_FWM = 10·log10( P_FWM / P_channel )
 */
double fwm_crosstalk_dB(double P_fwm_W, double P_channel_W);

/** Count the number of FWM products falling within a given channel */
int fwm_product_count(int N_channels, double *frequencies_THz,
                       double channel_bw_GHz, int target_channel);

/* ========================================================================
 * L2: Modulation Instability (MI)
 * ======================================================================== */

/**
 * Modulation instability gain spectrum:
 *
 * g_MI(Ω) = |β2·Ω| · √(Ω_c^2 - Ω^2)
 *
 * where Ω_c^2 = 4·γ·P0 / |β2| is the cutoff frequency.
 *
 * MI occurs ONLY in anomalous dispersion regime (β2 < 0).
 */
double mi_gain(double beta2, double gamma, double P0_W,
                double Omega_THz);

/**
 * MI cutoff frequency (maximum gain frequency):
 *
 * Ω_c = 2π·f_c = √(4·γ·P0/|β2|)
 */
double mi_cutoff_frequency(double beta2, double gamma, double P0_W);

/**
 * MI peak gain frequency:
 *
 * Ω_max = Ω_c / √2
 */
double mi_peak_gain_frequency(double beta2, double gamma, double P0_W);

/**
 * Maximum MI gain:
 *
 * g_max = 2·γ·P0
 */
double mi_max_gain(double gamma, double P0_W);

/**
 * MI sideband spectral spacing in wavelength domain:
 *
 * Δλ ≈ λ^2/(2π·c) · Ω_max
 */
double mi_wavelength_spacing_nm(double wavelength_nm,
                                 double beta2, double gamma, double P0_W);

/* ========================================================================
 * L2: Stimulated Raman Scattering (SRS)
 * ======================================================================== */

/**
 * Raman gain spectrum (simplified triangular approximation):
 *
 * g_R(Δν) = g_R_max · (Δν/Δν_R) for Δν < Δν_R
 *          = 0 for Δν > Δν_R
 *
 * where Δν_R ≈ 13.2 THz is Raman frequency shift in silica.
 */
double raman_gain_spectrum(double delta_freq_THz, double g_R_max,
                            double raman_shift_THz);

/**
 * Raman threshold power:
 *
 * P_th ≈ 16 · A_eff / (g_R_max · L_eff)
 */
double raman_threshold_power(double A_eff_um2, double g_R_max_m_per_W,
                              double L_eff_km);

/**
 * SRS-induced power transfer between two WDM channels.
 *
 * dP_s/dz = (g_R/A_eff)·P_p·P_s - α_s·P_s   (signal)
 * dP_p/dz = -(ν_p/ν_s)·(g_R/A_eff)·P_p·P_s - α_p·P_p   (pump)
 */
void srs_power_transfer(double *P_short, double *P_long,
                         double g_R_over_Aeff, double alpha_km,
                         double freq_ratio, double dz_km);

/**
 * Raman amplifier gain:
 *
 * G_R(dB) = 10·log10( exp( g_R·P_pump·L_eff / A_eff ) )
 *
 * (C.R. Giles model for distributed Raman amplification)
 */
double raman_amplifier_gain_db(double g_R_m_per_W, double P_pump_W,
                                 double L_eff_km, double A_eff_um2);

/* ========================================================================
 * L2: Stimulated Brillouin Scattering (SBS)
 * ======================================================================== */

/**
 * SBS threshold power:
 *
 * P_th ≈ 21 · A_eff / (g_B_max · L_eff)
 *
 * SBS is the lowest-threshold nonlinear effect in silica fiber (~1 mW
 * for narrow linewidth sources).
 */
double sbs_threshold_power(double A_eff_um2, double g_B_max_m_per_W,
                            double L_eff_km);

/**
 * SBS gain bandwidth broadening due to pump linewidth:
 *
 * Δν_eff = Δν_B + Δν_pump
 *
 * where Δν_B ≈ 20-100 MHz (Brillouin gain bandwidth in silica)
 */
double sbs_effective_bandwidth(double brillouin_bw_MHz,
                                double pump_linewidth_MHz);

/**
 * SBS threshold increase due to linewidth broadening:
 *
 * P_th(Δν_eff) ≈ P_th(Δν_B) · (Δν_eff / Δν_B)
 */
double sbs_threshold_with_linewidth(double P_th_narrow,
                                     double delta_nu_eff_MHz,
                                     double delta_nu_B_MHz);

/**
 * SBS frequency shift in silica fiber:
 *
 * ν_B = 2·n·v_A / λ ≈ 11 GHz at 1550 nm
 *
 * where v_A ≈ 5960 m/s is the acoustic velocity in silica.
 */
double sbs_frequency_shift(double n_eff, double acoustic_velocity_m_per_s,
                            double wavelength_nm);

/* ========================================================================
 * L5: Combined Nonlinear Penalty Estimation
 * ======================================================================== */

/**
 * Nonlinear SNR (SNR_NL) from Gaussian Noise model:
 *
 * SNR_NL = P_ch / P_NLI
 *
 * where P_NLI is the total nonlinear interference power.
 */
double nonlinear_snr(double P_ch_W, double P_nli_W);

/**
 * Total effective SNR including ASE and NLI:
 *
 * 1/SNR_total = 1/SNR_ASE + 1/SNR_NLI
 */
double total_effective_snr(double snr_ase_linear, double snr_nli_linear);

/**
 * Nonlinear penalty in dB:
 *
 * ΔP_NL = SNR_back2back_dB - SNR_total_dB
 */
double nonlinear_penalty_dB(double snr_b2b_linear, double snr_total_linear);

/** Optimum launch power: balances ASE and NLI */
double optimum_launch_power_dBm(double N_span, double alpha_dB_per_km,
                                 double L_span_km, double gamma,
                                 double NF_dB, double N_ch,
                                 double channel_spacing_GHz);

#endif /* FIBER_NONLINEAR_H */
