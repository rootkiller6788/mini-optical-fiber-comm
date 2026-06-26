/**
 * fiber_nonlinear.c — Nonlinear Fiber Effects Implementation
 *
 * Implements the five major nonlinear effects in optical fibers:
 *   1. Self-Phase Modulation (SPM) — Kerr effect on a single channel
 *   2. Cross-Phase Modulation (XPM) — Kerr coupling between WDM channels
 *   3. Four-Wave Mixing (FWM) — Third-order parametric process
 *   4. Stimulated Raman Scattering (SRS) — Inelastic phonon scattering
 *   5. Stimulated Brillouin Scattering (SBS) — Acoustic phonon scattering
 *
 * Also implements Modulation Instability (MI) gain spectrum analysis
 * and combined nonlinear penalty estimation via the GN model.
 *
 * Reference: Agrawal, "Nonlinear Fiber Optics" (6th Ed, 2019), Ch. 3-9
 *            Poggiolini et al., "The GN Model of Fiber Non-Linear Propagation"
 *              JLT 2014
 *
 * L1: Nonlinear effect definitions with precise formulas
 * L2: Physical mechanisms — Kerr, Raman, Brillouin
 * L3: Coupled NLSE, phase-matching conditions
 * L5: Modulation instability gain spectrum, FWM efficiency
 * L6: SPM spectral broadening, WDM nonlinear crosstalk
 * L7: Nonlinearity management in long-haul WDM systems
 */

#include "../include/fiber_nonlinear.h"
#include <math.h>
#include <stdlib.h>
#include <assert.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ========================================================================
 * SELF-PHASE MODULATION (SPM)
 * ======================================================================== */

double effective_length(double alpha_per_km, double L_km)
{
    if (fabs(alpha_per_km) < 1e-15) return L_km;
    return (1.0 - exp(-alpha_per_km * L_km)) / alpha_per_km;
}

double spm_phase_shift(double gamma, double peak_power_W,
                        double effective_length_km)
{
    /* φ_max = γ · P0 · L_eff */
    return gamma * peak_power_W * effective_length_km;
}

double spm_chirp(double gamma, double effective_length_km,
                  double dP_dt)
{
    /* δω = -γ · L_eff · dP/dt */
    return -gamma * effective_length_km * dP_dt;
}

double spm_spectral_broadening(double phi_max, double initial_bw_THz)
{
    /* Broadening factor for Gaussian pulse:
     * Δω_out / Δω_in = sqrt(1 + 4/√3 · φ_max^2)
     * Reference: Agrawal §4.1.2
     */
    double factor = sqrt(1.0 + (4.0 / sqrt(3.0)) * phi_max * phi_max);
    return initial_bw_THz * factor;
}

int spm_spectral_peaks(double phi_max)
{
    /* The SPM-broadened spectrum exhibits multiple peaks.
     * Approximate number of peaks on each side: φ_max/π
     * Total peaks ≈ 2·φ_max/π + 1
     */
    int n = (int)(phi_max / M_PI);
    return 2 * n + 1;
}

double spm_compression_factor(double phi_max, double beta2,
                               double T0_ps)
{
    /* In anomalous dispersion (β2 < 0), SPM-induced chirp
     * can compensate chirp from dispersion, causing compression.
     * Compression factor ≈ 1/(1 + φ_max^2) for optimal case.
     */
    (void)T0_ps;
    if (beta2 >= 0.0) return 1.0;  /* No compression in normal dispersion */
    return 1.0 / (1.0 + phi_max * phi_max);
}

/* ========================================================================
 * CROSS-PHASE MODULATION (XPM)
 * ======================================================================== */

double xpm_phase_shift(double gamma, double effective_length_km,
                        double interferer_power_W)
{
    /* XPM on one channel from another: φ_XPM = 2·γ·L_eff·P_j
     * Factor 2 because orthogonal polarization XPM is twice SPM.
     */
    return 2.0 * gamma * effective_length_km * interferer_power_W;
}

double xpm_frequency_shift(double gamma, double walk_off_length_km,
                            double interferer_power_W,
                            double delta_beta1_ps_per_km)
{
    /* Frequency shift from XPM with walk-off:
     * Δν = (γ/2π) · P_j · (1 - exp(-α·L_W)) / (α·Δβ1)
     * Simplified for L_W << α^(-1):
     */
    (void)walk_off_length_km;
    return gamma * interferer_power_W * fabs(delta_beta1_ps_per_km)
           / (2.0 * M_PI);
}

double walkoff_length(double T0_ps, double D_ps_nm_km,
                       double wavelength_spacing_nm)
{
    /* L_W = T0 / |β1(λ1) - β1(λ2)|
     * Δβ1 ≈ D · Δλ
     * β1 in ps/km, D in ps/(nm·km), Δλ in nm
     */
    double delta_beta1 = fabs(D_ps_nm_km * wavelength_spacing_nm);
    if (delta_beta1 < 1e-20) return 1e6;  /* Effectively infinite */
    return T0_ps / delta_beta1;
}

/* ========================================================================
 * FOUR-WAVE MIXING (FWM)
 * ======================================================================== */

double fwm_phase_mismatch(double beta_s, double beta_i,
                           double beta_p, int is_degenerate)
{
    /* Phase mismatch Δβ:
     * Degenerate (ωi=ωj):  Δβ = β_s + β_i - 2β_p
     * Non-degenerate:        Δβ = β_s + β_i - β_p - β_q
     */
    if (is_degenerate)
        return beta_s + beta_i - 2.0 * beta_p;
    else
        return beta_s + beta_i - beta_p - beta_p;
    /* Note: For non-degenerate, beta_p and beta_q would be two pump freqs */
}

double fwm_phase_mismatch_from_dispersion(double beta2, double beta3,
                                           double delta_f1_THz,
                                           double delta_f2_THz)
{
    /* Δβ = β2·(2π)^2·Δf1·Δf2 + β3·(2π)^3/2 · Δf1·Δf2·(Δf1+Δf2)
     *
     * For degenerate case where Δf1 = Δf2 = Δf:
     *   Δβ = β2·(2π·Δf)^2 + β3·(2π·Δf)^4/12 + ...
     */
    double omega1 = 2.0 * M_PI * delta_f1_THz;
    double omega2 = 2.0 * M_PI * delta_f2_THz;

    double delta_beta  = beta2 * omega1 * omega2;
    delta_beta += 0.5 * beta3 * omega1 * omega2 * (omega1 + omega2);

    return delta_beta;
}

double fwm_efficiency(double alpha_per_km, double L_km,
                       double delta_beta)
{
    /* FWM efficiency η:
     *
     * η = α^2/(α^2+Δβ^2) · [1 + 4e^(-αL)·sin^2(ΔβL/2)/(1-e^(-αL))^2]
     *
     * Reference: Agrawal §10.3, Eq. (10.2.20)
     */
    double a  = alpha_per_km;
    double aL = a * L_km;
    double a2_db2 = a * a + delta_beta * delta_beta;

    if (a2_db2 < 1e-30) return 0.0;

    double term1 = (a * a) / a2_db2;

    double exp_aL   = exp(-aL);
    double sin_term = sin(delta_beta * L_km * 0.5);
    double denom    = 1.0 - exp_aL;
    if (denom * denom < 1e-30) return term1;

    double term2 = 1.0 + 4.0 * exp_aL * sin_term * sin_term / (denom * denom);

    return term1 * term2;
}

double fwm_power_degenerate(double gamma, double L_eff_km,
                             double alpha_per_km, double L_km,
                             double eta, double P_pump_W,
                             double P_signal_W)
{
    /* Degenerate FWM power:
     * P_FWM = η · (γ·L_eff)^2 · P_p^2 · P_s · exp(-α·L)
     */
    double gl = gamma * L_eff_km;
    return eta * gl * gl * P_pump_W * P_pump_W * P_signal_W
           * exp(-alpha_per_km * L_km);
}

double fwm_crosstalk_dB(double P_fwm_W, double P_channel_W)
{
    if (P_channel_W < 1e-20) return -100.0;
    return 10.0 * log10(P_fwm_W / P_channel_W);
}

int fwm_product_count(int N_channels, double *frequencies_THz,
                       double channel_bw_GHz, int target_channel)
{
    /* Count how many non-degenerate FWM products
     * ω_fwm = ω_i + ω_j - ω_k (i≠k, j≠k)
     * fall within target channel bandwidth.
     */
    int count = 0;
    double f_target = frequencies_THz[target_channel];
    double half_bw = channel_bw_GHz * 0.5 * 1e-3;  /* GHz → THz */

    for (int i = 0; i < N_channels; i++) {
        for (int j = i; j < N_channels; j++) {
            for (int k = 0; k < N_channels; k++) {
                if (k == i || k == j) continue;
                double f_fwm = frequencies_THz[i] + frequencies_THz[j]
                             - frequencies_THz[k];
                if (fabs(f_fwm - f_target) <= half_bw)
                    count++;
            }
        }
    }
    return count;
}

/* ========================================================================
 * MODULATION INSTABILITY (MI)
 * ======================================================================== */

double mi_gain(double beta2, double gamma, double P0_W,
                double Omega_THz)
{
    /* MI gain only in anomalous dispersion (β2 < 0):
     *
     * g_MI(Ω) = |β2·Ω| · √(Ω_c^2 - Ω^2)
     *
     * where Ω_c^2 = 4·γ·P0 / |β2|
     *
     * For β2 > 0 (normal dispersion), g_MI = 0.
     */
    if (beta2 >= 0.0) return 0.0;

    double Omega_rad = 2.0 * M_PI * Omega_THz;  /* THz → rad/ps */
    double beta2_abs = fabs(beta2);
    double Omega_c_sq = 4.0 * gamma * P0_W / beta2_abs;

    if (Omega_rad * Omega_rad >= Omega_c_sq) return 0.0;

    return beta2_abs * fabs(Omega_rad)
           * sqrt(Omega_c_sq - Omega_rad * Omega_rad);
}

double mi_cutoff_frequency(double beta2, double gamma, double P0_W)
{
    if (beta2 >= 0.0) return 0.0;
    double Omega_c = sqrt(4.0 * gamma * P0_W / fabs(beta2));
    return Omega_c / (2.0 * M_PI);  /* rad/ps → THz */
}

double mi_peak_gain_frequency(double beta2, double gamma, double P0_W)
{
    /* Ω_max = Ω_c / √2 */
    double Omega_c = mi_cutoff_frequency(beta2, gamma, P0_W)
                     * (2.0 * M_PI);  /* THz → rad/ps */
    return Omega_c / (sqrt(2.0) * 2.0 * M_PI);  /* back to THz */
}

double mi_max_gain(double gamma, double P0_W)
{
    return 2.0 * gamma * P0_W;
}

double mi_wavelength_spacing_nm(double wavelength_nm,
                                 double beta2, double gamma, double P0_W)
{
    /* Δλ = λ^2/(2πc) · Ω_max
     *    = λ^2/(2πc) · Ω_c/√2
     */
    double Omega_max = 2.0 * M_PI * mi_peak_gain_frequency(beta2, gamma, P0_W);
    double c_nm_per_ps = 299792.458 * 1e3;  /* km/s → nm/ps */
    return wavelength_nm * wavelength_nm * Omega_max
           / (2.0 * M_PI * c_nm_per_ps);
}

/* ========================================================================
 * STIMULATED RAMAN SCATTERING (SRS)
 * ======================================================================== */

double raman_gain_spectrum(double delta_freq_THz, double g_R_max,
                            double raman_shift_THz)
{
    /* Simplified triangular Raman gain spectrum:
     * g_R(Δν) = g_R_max · Δν/Δν_R for 0 < Δν < Δν_R
     *          ≈ g_R_max · exp(-(Δν-Δν_R)^2/(2σ^2))  (Gaussian tail)
     *          = 0 for Δν > 2·Δν_R
     */
    if (delta_freq_THz <= 0.0 || delta_freq_THz > 2.0 * raman_shift_THz)
        return 0.0;

    if (delta_freq_THz <= raman_shift_THz)
        return g_R_max * delta_freq_THz / raman_shift_THz;

    /* Gaussian tail after peak */
    double sigma = raman_shift_THz * 0.5;
    double x = (delta_freq_THz - raman_shift_THz) / sigma;
    return g_R_max * exp(-0.5 * x * x);
}

double raman_threshold_power(double A_eff_um2, double g_R_max_m_per_W,
                              double L_eff_km)
{
    /* Raman threshold (Smith 1972):
     * P_th ≈ 16 · A_eff / (g_R_max · L_eff)
     *
     * A_eff in μm^2, g_R_max in m/W, L_eff in km.
     * Convert A_eff from μm^2 to m^2: multiply by 1e-12.
     * Convert L_eff from km to m: multiply by 1e3.
     *
     * P_th [W] = 16 · A_eff[μm^2]·1e-12 / (g_R_max[m/W] · L_eff[km]·1e3)
     *          = 16 · A_eff·1e-15 / (g_R_max · L_eff)
     */
    double A_eff_m2  = A_eff_um2 * 1e-12;
    double L_eff_m   = L_eff_km * 1e3;
    if (g_R_max_m_per_W * L_eff_m < 1e-20) return 1e6;
    return 16.0 * A_eff_m2 / (g_R_max_m_per_W * L_eff_m);
}

void srs_power_transfer(double *P_short, double *P_long,
                         double g_R_over_Aeff, double alpha_km,
                         double freq_ratio, double dz_km)
{
    /* Coupled equations for SRS power transfer:
     *
     * dP_s/dz = (g_R/Aeff)·P_p·P_s - α_s·P_s
     * dP_p/dz = -(ν_p/ν_s)·(g_R/Aeff)·P_p·P_s - α_p·P_p
     *
     * P_short = signal (shorter wavelength → higher frequency → pump)
     * P_long  = pump (longer wavelength → lower frequency → signal)
     *
     * Actually: higher frequency = pump, lower frequency = signal.
     * P_short is the shorter wavelength channel (higher freq = pump).
     */
    double P_p = *P_short;  /* Higher frequency = pump */
    double P_s = *P_long;   /* Lower frequency = signal (= Stokes) */

    double dP_p = (-freq_ratio * g_R_over_Aeff * P_p * P_s
                   - alpha_km * P_p) * dz_km;
    double dP_s = (g_R_over_Aeff * P_p * P_s
                   - alpha_km * P_s) * dz_km;

    *P_short = P_p + dP_p;
    *P_long  = P_s + dP_s;

    /* Clamp to non-negative */
    if (*P_short < 0.0) *P_short = 0.0;
    if (*P_long  < 0.0) *P_long  = 0.0;
}

double raman_amplifier_gain_db(double g_R_m_per_W, double P_pump_W,
                                 double L_eff_km, double A_eff_um2)
{
    /* Distributed Raman amplifier gain:
     *
     * G_R = exp( g_R · P_pump · L_eff / A_eff )
     *
     * G_dB = 10·log10(G_R) = 4.343 · g_R · P_pump · L_eff / A_eff
     */
    double A_eff_m2 = A_eff_um2 * 1e-12;
    double L_eff_m  = L_eff_km * 1e3;
    if (A_eff_m2 < 1e-20) return 0.0;
    double G_linear = exp(g_R_m_per_W * P_pump_W * L_eff_m / A_eff_m2);
    return 10.0 * log10(G_linear);
}

/* ========================================================================
 * STIMULATED BRILLOUIN SCATTERING (SBS)
 * ======================================================================== */

double sbs_threshold_power(double A_eff_um2, double g_B_max_m_per_W,
                            double L_eff_km)
{
    /* SBS threshold (Smith):
     * P_th ≈ 21 · A_eff / (g_B_max · L_eff)
     *
     * SBS threshold is much lower than SRS because g_B is ~1000× larger.
     */
    double A_eff_m2 = A_eff_um2 * 1e-12;
    double L_eff_m  = L_eff_km * 1e3;
    if (g_B_max_m_per_W * L_eff_m < 1e-20) return 1e6;
    return 21.0 * A_eff_m2 / (g_B_max_m_per_W * L_eff_m);
}

double sbs_effective_bandwidth(double brillouin_bw_MHz,
                                double pump_linewidth_MHz)
{
    /* Effective Brillouin bandwidth considering pump linewidth:
     * Δν_eff = Δν_B + Δν_pump
     *
     * For a Lorentzian pump: convolve linewidths by addition.
     */
    return brillouin_bw_MHz + pump_linewidth_MHz;
}

double sbs_threshold_with_linewidth(double P_th_narrow,
                                     double delta_nu_eff_MHz,
                                     double delta_nu_B_MHz)
{
    /* Linewidth broadening increases SBS threshold proportionally:
     * P_th(Δν) ≈ P_th(Δν_B) · (Δν_eff / Δν_B)
     */
    if (delta_nu_B_MHz < 1e-6) return P_th_narrow;
    return P_th_narrow * delta_nu_eff_MHz / delta_nu_B_MHz;
}

double sbs_frequency_shift(double n_eff, double acoustic_velocity_m_per_s,
                            double wavelength_nm)
{
    /* Brillouin frequency shift: ν_B = 2·n·v_A / λ
     *
     * For silica: n_eff ≈ 1.45, v_A ≈ 5960 m/s
     * At 1550 nm: ν_B ≈ 2·1.45·5960/1550e-9 ≈ 11.15 GHz
     */
    double lambda_m = wavelength_nm * 1e-9;
    return 2.0 * n_eff * acoustic_velocity_m_per_s / lambda_m;
}

/* ========================================================================
 * COMBINED NONLINEAR PENALTY (GN MODEL)
 * ======================================================================== */

double nonlinear_snr(double P_ch_W, double P_nli_W)
{
    if (P_nli_W < 1e-20) return 1e6;  /* Effectively infinite SNR */
    return P_ch_W / P_nli_W;
}

double total_effective_snr(double snr_ase_linear, double snr_nli_linear)
{
    /* 1/SNR_total = 1/SNR_ASE + 1/SNR_NLI */
    if (snr_ase_linear < 1e-20) return snr_nli_linear;
    if (snr_nli_linear < 1e-20) return snr_ase_linear;
    return 1.0 / (1.0 / snr_ase_linear + 1.0 / snr_nli_linear);
}

double nonlinear_penalty_dB(double snr_b2b_linear, double snr_total_linear)
{
    if (snr_total_linear < 1e-20) return 100.0;
    return 10.0 * log10(snr_b2b_linear / snr_total_linear);
}

double optimum_launch_power_dBm(double N_span, double alpha_dB_per_km,
                                 double L_span_km, double gamma,
                                 double NF_dB, double N_ch,
                                 double channel_spacing_GHz)
{
    /* Optimal launch power per channel that balances ASE and NLI.
     *
     * From GN model (Poggiolini):
     * P_opt^3 ∝ (N_s·α·h·ν·NF) / (N_ch·γ^2·L_eff^2)
     *
     * Simplified: P_opt = [ N_s · α · h·ν · 10^(NF/10) / (γ^2·L_eff) ]^(1/3)
     *
     * Convert to dBm for output.
     */
    double h_nu = 1.28e-19;  /* J at 1550 nm (approx) */
    double NF_linear = pow(10.0, NF_dB / 10.0);
    double alpha_lin = alpha_dB_per_km / 4.342944819;
    double L_eff = effective_length(alpha_dB_per_km, L_span_km);

    /* GN model simplified optimum (per channel, in Watts) */
    double constant = N_span * alpha_lin * h_nu * NF_linear;
    double denom = gamma * gamma * L_eff * L_eff;
    if (denom < 1e-40) denom = 1e-40;

    (void)N_ch; (void)channel_spacing_GHz;
    double P_opt_W = pow(constant / denom, 1.0 / 3.0);

    /* Convert W → dBm */
    return 10.0 * log10(P_opt_W * 1000.0);
}
