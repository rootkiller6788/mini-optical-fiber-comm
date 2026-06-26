/**
 * fiber_components.c — Optical Communication Component Models
 *
 * Implements physical models for key optical communication components:
 *   - Semiconductor laser diode (rate equations)
 *   - Mach-Zehnder modulator (electro-optic transfer function)
 *   - Photodetector (PIN and APD with noise models)
 *   - EDFA optical amplifier (Giles model with gain saturation)
 *   - Optical filters (Gaussian, FBG, AWG)
 *   - Passive optical components (couplers, circulators)
 *
 * Reference: Agrawal, "Fiber-Optic Communication Systems" (5th Ed, 2021)
 *            Coldren & Corzine, "Diode Lasers and Photonic Integrated Circuits"
 *            Desurvire, "Erbium-Doped Fiber Amplifiers: Principles and Applications"
 *
 * L1: Component definitions and key performance parameters
 * L2: Rate equations, modulation transfer functions, photodetection physics
 * L5: EDFA gain model, filter optimization
 * L6: MZM IQ modulator, APD optimal gain, EDFA cascade analysis
 * L7: Component models for system-level simulation
 */

#include "../include/fiber_components.h"
#include <math.h>
#include <stdlib.h>
#include <assert.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Physical constants */
#define Q_ELECTRON  1.602176634e-19   /* Electron charge [C] */
#define H_PLANCK    6.62607015e-34    /* Planck constant [J·s] */
#define K_BOLTZMANN 1.380649e-23      /* Boltzmann constant [J/K] */
#define C_VACUUM    299792458.0       /* Speed of light [m/s] */

/* ========================================================================
 * LASER DIODE — Rate Equations
 * ======================================================================== */

int laser_steady_state(const LaserRateEq *params, double I_mA,
                        double *N_out, double *S_out)
{
    if (!params || !N_out || !S_out) return -1;

    /* Steady-state rate equations:
     *
     * dN/dt = I/(q·V) - g0·(N-N_tr)·S - N/τ_N = 0
     * dS/dt = Γ·g0·(N-N_tr)·S - S/τ_p + Γ·β_sp·N/τ_N = 0
     *
     * Solve iteratively (Newton-Raphson or simple fixed-point).
     *
     * At low injection: S ≈ 0, N ≈ I·τ_N/(q·V).
     * Above threshold: N ≈ N_th (clamped), S ≈ τ_p·(I - I_th)/(q·V).
     */

    double I_A = I_mA * 1e-3;  /* mA → A */
    double qV  = Q_ELECTRON * params->V_active;

    /* Estimate threshold carrier density: N_th = N_tr + 1/(Γ·g0·τ_p) */
    double N_th = params->N_tr + 1.0
                  / (params->Gamma * params->g0 * params->tau_p * 1e-12);

    /* Compute carrier density at given current (above threshold, clamped) */
    if (I_A <= qV * N_th / (params->tau_N * 1e-9)) {
        /* Below threshold */
        *N_out = I_A * (params->tau_N * 1e-9) / qV;
        *S_out = 0.0;
    } else {
        /* Above threshold: N clamped at N_th */
        *N_out = N_th;
        /* S = τ_p · (I - I_th) / (q·V_active) */
        double I_th_A = qV * N_th / (params->tau_N * 1e-9);
        *S_out = (params->tau_p * 1e-12) * (I_A - I_th_A) / qV;
        if (*S_out < 0.0) *S_out = 0.0;
    }

    return 0;
}

double laser_output_power(const LaserRateEq *params, double S,
                           double wavelength_nm, double eta_d)
{
    /* P_out = η_d · (h·ν) · (V_active·S/Γ) · v_g · α_m
     *
     * α_m = (1/L)·ln(1/R) is mirror loss.
     * v_g·α_m ≈ 1/τ_p (photon lifetime relates to mirror loss).
     *
     * Simplified: P_out ≈ η_d · h·ν · V_active · S / (Γ·τ_p)
     */
    if (!params) return 0.0;
    double nu = C_VACUUM / (wavelength_nm * 1e-9);  /* Hz */
    double tau_p_s = params->tau_p * 1e-12;  /* ps → s */
    if (params->Gamma * tau_p_s < 1e-30) return 0.0;
    return eta_d * H_PLANCK * nu * params->V_active * S
           / (params->Gamma * tau_p_s);
}

double laser_threshold_current(const LaserRateEq *params)
{
    /* I_th = q·V_active·N_th / τ_N
     * where N_th = N_tr + 1/(Γ·g0·τ_p)
     */
    if (!params) return 0.0;
    double N_th = params->N_tr + 1.0
                  / (params->Gamma * params->g0 * params->tau_p * 1e-12);
    double I_A = Q_ELECTRON * params->V_active * N_th
                 / (params->tau_N * 1e-9);
    return I_A * 1e3;  /* A → mA */
}

double laser_rin_spectrum(const LaserRateEq *params, double freq_GHz,
                           double I_mA)
{
    /* Relative Intensity Noise (RIN):
     *
     * RIN(f) ∝ 1 / (f_r^4 + γ_r^2·f^2 + ...)
     *
     * where f_r ∝ √(I - I_th) is relaxation oscillation frequency.
     * Below resonance: RIN ~ 1/I^3 above threshold.
     *
     * Simplified model: RIN at given frequency.
     */
    if (!params || freq_GHz < 0.0) return -160.0;

    double I_th = laser_threshold_current(params);
    if (I_mA <= I_th) return -120.0;  /* Below threshold: high RIN */

    double I_above = I_mA - I_th;

    /* Relaxation frequency: f_r ≈ (1/2π)·√(Γ·g0·S/τ_p) */
    double N_th = params->N_tr + 1.0
                  / (params->Gamma * params->g0 * params->tau_p * 1e-12);
    double qV = Q_ELECTRON * params->V_active;
    double I_A = I_mA * 1e-3;
    double I_th_A = qV * N_th / (params->tau_N * 1e-9);
    double S = (params->tau_p * 1e-12) * (I_A - I_th_A) / qV;
    if (S < 0.0) S = 0.0;
    double f_r = sqrt(params->Gamma * params->g0 * S / (params->tau_p * 1e-12))
                 / (2.0 * M_PI) * 1e-9;  /* Hz → GHz */

    if (f_r < 1e-9) return -140.0;

    /* Damping rate: γ_r ≈ K·f_r^2 + 1/τ_N */
    double K_f = 0.3;  /* ns, typical for DFB lasers */
    double gamma_r = K_f * f_r * f_r + 1.0 / (params->tau_N * 1e-9);

    double f = freq_GHz;
    double denom = (f_r*f_r - f*f)*(f_r*f_r - f*f) + gamma_r*gamma_r * f*f;
    if (denom < 1e-30) denom = 1e-30;

    /* RIN ~ (f^2 + γ_r^2/4) / denom, scaled to typical values */
    double rin = (f*f + gamma_r*gamma_r*0.25) / denom;
    /* Convert to dB/Hz: typical RIN ~ -160 to -140 dB/Hz */
    double rin_base = -155.0 + 10.0 * log10(I_above / 10.0 + 1.0);
    double scale = 1e-12 / f_r;  /* Scale factor */

    return rin_base + 10.0 * log10(rin * scale + 1e-30);
}

double laser_frequency_chirp(double alpha_H, double dP_dt_mW_ns,
                              double P_mW)
{
    /* Henry's formula for frequency chirp under direct modulation:
     *
     * Δν(t) = (α_H/4π) · (1/P)·(dP/dt)
     *
     * α_H: linewidth enhancement factor (typically 3-7 for DFB lasers)
     */
    if (P_mW < 1e-9) return 0.0;
    return (alpha_H / (4.0 * M_PI)) * (dP_dt_mW_ns / P_mW);
}

double schawlow_townes_linewidth(double freq_THz, double cavity_bw_MHz,
                                  double P_out_mW)
{
    /* Schawlow-Townes linewidth (modified):
     *
     * Δν = π·h·ν·(Δν_c)^2 / P_out · (1 + α_H^2)
     *
     * where Δν_c is the cold cavity linewidth.
     * α_H^2 ≈ 1+Nsp multiplier accounts for amplitude-phase coupling.
     *
     * Without α_H (ideal laser):
     *   Δν_ST = π·h·ν·(Δν_c)^2 / P_out
     */
    double nu = freq_THz * 1e12;  /* THz → Hz */
    double delta_nu_c = cavity_bw_MHz * 1e6;  /* MHz → Hz */
    double P_W = P_out_mW * 1e-3;
    if (P_W < 1e-15) return 1e6;

    return M_PI * H_PLANCK * nu * delta_nu_c * delta_nu_c / P_W;
}

/* ========================================================================
 * MACH-ZEHNDER MODULATOR
 * ======================================================================== */

double mzm_intensity_transfer(double V_applied, double V_pi, double V_bias)
{
    /* P_out/P_in = cos²( π·(V + V_bias) / (2·V_pi) )
     *
     * Push-pull MZM with bias.
     */
    if (V_pi < 1e-9) return 1.0;
    double phi = M_PI * (V_applied + V_bias) / (2.0 * V_pi);
    double c = cos(phi);
    return c * c;
}

ComplexField mzm_field_transfer(const ComplexField E_in,
                                 double V_applied, double V_pi,
                                 double V_bias, double alpha_chirp)
{
    /* E_out = E_in · cos(π·(V+V_bias)/(2·V_pi)) · exp(i·π·α·(V+V_bias)/(2·V_pi))
     *
     * The φ_I = π·(V+V_bias)/(2·V_pi) is the phase in each arm.
     * α_chirp controls residual phase modulation (chirp).
     */
    if (V_pi < 1e-9) return E_in;

    double phi = M_PI * (V_applied + V_bias) / (2.0 * V_pi);
    double cos_phi = cos(phi);

    return E_in * cos_phi * cexp(I * alpha_chirp * phi);
}

double mzm_extinction_ratio(double V_bias, double V_pi)
{
    /* ER = 10·log10(P_1/P_0)
     * P_1 = cos²(π·V_bias/(2V_pi)) (max)
     * P_0 = cos²(π·(V_pi+V_bias)/(2V_pi)) (min)
     */
    double P1 = mzm_intensity_transfer(0.0, V_pi, V_bias);
    double P0 = mzm_intensity_transfer(V_pi, V_pi, V_bias);
    if (P0 < 1e-20) return 100.0;
    return 10.0 * log10(P1 / P0);
}

double mzm_chirp_parameter(double V_pi_arm1, double V_pi_arm2)
{
    /* Chirp parameter α:
     * α = (V_pi1 - V_pi2) / (V_pi1 + V_pi2)
     *
     * Zero chirp when V_pi1 = V_pi2 (balanced push-pull).
     */
    double sum = V_pi_arm1 + V_pi_arm2;
    if (sum < 1e-9) return 0.0;
    return (V_pi_arm1 - V_pi_arm2) / sum;
}

double mzm_bias_quadrature(double V_pi)  { return V_pi / 2.0; }
double mzm_bias_null(double V_pi)        { return V_pi; }
double mzm_bias_peak(double V_pi)        { return 0.0; }

ComplexField iq_modulator_output(const ComplexField E_in,
                                  double V_I, double V_Q,
                                  double V_pi, double V_bias)
{
    /* IQ modulator: two MZMs in quadrature (one with 90° phase shift).
     *
     * E_out = E_in · 0.5 · [cos(π·V_I/(2V_pi)) + i·cos(π·V_Q/(2V_pi))]
     *
     * Each MZM biased at null for carrier suppression.
     * Phase shifter adds π/2 to Q arm.
     */
    if (V_pi < 1e-9) return E_in * 0.5;

    double phi_I = M_PI * (V_I + V_bias) / (2.0 * V_pi);
    double phi_Q = M_PI * (V_Q + V_bias) / (2.0 * V_pi);

    return E_in * 0.5 * (cos(phi_I) + I * cos(phi_Q));
}

/* ========================================================================
 * PHOTODETECTOR
 * ======================================================================== */

double photocurrent(double optical_power_mW, double responsivity_AW)
{
    /* I_ph = R · P_in [A] */
    return responsivity_AW * optical_power_mW * 1e-3;
}

double shot_noise_variance(double photocurrent_A, double bandwidth_GHz)
{
    /* σ_shot^2 = 2·q·I_ph·Δf */
    return 2.0 * Q_ELECTRON * photocurrent_A * bandwidth_GHz * 1e9;
}

double thermal_noise_variance(double temperature_K, double bandwidth_GHz,
                               double load_resistance_ohm)
{
    /* σ_th^2 = 4·k_B·T·Δf / R_L */
    if (load_resistance_ohm < 1e-9) return 1e6;
    return 4.0 * K_BOLTZMANN * temperature_K * bandwidth_GHz * 1e9
           / load_resistance_ohm;
}

double pin_snr(double optical_power_mW, double responsivity_AW,
                double bandwidth_GHz, double thermal_noise_pA_per_sqrtHz,
                double temperature_K)
{
    /* SNR for PIN receiver:
     *
     * SNR = (I_ph)^2 / (σ_shot^2 + σ_th^2)
     *
     * where I_ph = R·P_in
     */
    double I_ph = photocurrent(optical_power_mW, responsivity_AW);
    double sigma_shot2 = shot_noise_variance(I_ph, bandwidth_GHz);

    /* Thermal noise: i_th * √Δf → i_th^2 * Δf */
    double sigma_th_pA = thermal_noise_pA_per_sqrtHz;  /* pA/√Hz */
    double sigma_th2 = sigma_th_pA * sigma_th_pA * 1e-24
                       * bandwidth_GHz * 1e9;  /* (pA)^2 → A^2 */

    (void)temperature_K;
    return I_ph * I_ph / (sigma_shot2 + sigma_th2 + 1e-30);
}

double apd_snr(double optical_power_mW, double responsivity_AW,
                double M_gain, double k_eff,
                double bandwidth_GHz, double thermal_noise_pA_per_sqrtHz,
                double temperature_K)
{
    /* SNR for APD receiver:
     *
     * SNR = (M·R·P_in)^2 /
     *       [2q·(R·P_in)·M^2·F(M)·Δf + σ_th^2]
     *
     * where F(M) = k·M + (1-k)·(2 - 1/M) is excess noise factor.
     */
    double I_ph0 = photocurrent(optical_power_mW, responsivity_AW);
    double I_ph  = I_ph0 * M_gain;  /* Multiplied current */

    /* Excess noise factor */
    double F_M = k_eff * M_gain + (1.0 - k_eff) * (2.0 - 1.0 / M_gain);

    double sigma_shot2 = 2.0 * Q_ELECTRON * I_ph0
                         * M_gain * M_gain * F_M
                         * bandwidth_GHz * 1e9;

    double sigma_th_pA = thermal_noise_pA_per_sqrtHz;
    double sigma_th2 = sigma_th_pA * sigma_th_pA * 1e-24
                       * bandwidth_GHz * 1e9;

    (void)temperature_K;
    return I_ph * I_ph / (sigma_shot2 + sigma_th2 + 1e-30);
}

double apd_optimal_gain(double k_eff, double thermal_noise_pA_per_sqrtHz,
                         double optical_power_mW, double bandwidth_GHz,
                         double responsivity_AW, double e_charge)
{
    /* Optimal APD gain that maximizes SNR:
     *
     * M_opt ≈ [(σ_th^2)/(q·k·I_ph0·Δf)]^(1/3)
     *
     * For small k (k_eff ≈ 0.01 for Si APD): M_opt can be 100-500.
     * For larger k (k_eff ≈ 0.7 for InGaAs APD): M_opt ≈ 10-20.
     */
    double I_ph0 = photocurrent(optical_power_mW, responsivity_AW);
    double sigma_th_pA = thermal_noise_pA_per_sqrtHz;
    double sigma_th2 = sigma_th_pA * sigma_th_pA * 1e-24
                       * bandwidth_GHz * 1e9;

    double denom = e_charge * k_eff * I_ph0 * bandwidth_GHz * 1e9;
    if (denom < 1e-30 || k_eff < 1e-9) return 100.0;

    return pow(sigma_th2 / denom, 1.0 / 3.0);
}

double coherent_beat_current(double P_sig_mW, double P_LO_mW,
                              double responsivity_AW)
{
    /* Beat current between signal and LO in coherent receiver:
     *
     * I_sig = 2·R·√(P_sig·P_LO)
     *
     * This is the peak AC current. The DC component is R·(P_sig+P_LO).
     */
    return 2.0 * responsivity_AW
           * sqrt(P_sig_mW * 1e-3 * P_LO_mW * 1e-3);
}

double responsivity_from_qe(double quantum_efficiency, double wavelength_nm)
{
    /* R = η·q·λ / (h·c)  [A/W] */
    return quantum_efficiency * Q_ELECTRON * wavelength_nm * 1e-9
           / (H_PLANCK * C_VACUUM);
}

double qe_from_responsivity(double responsivity_AW, double wavelength_nm)
{
    /* η = R·h·c / (q·λ) */
    double hc_over_lambda = H_PLANCK * C_VACUUM / (wavelength_nm * 1e-9);
    if (hc_over_lambda < 1e-30) return 0.0;
    return responsivity_AW * Q_ELECTRON / hc_over_lambda;
    /* Corrected: η = R · h·c / (q·λ) */
}

/* ========================================================================
 * EDFA
 * ======================================================================== */

double edfa_gain_saturated(double G0_linear, double P_in_mW,
                            double P_sat_mW)
{
    /* Saturated EDFA gain (implicit equation):
     *
     * G = G0 · exp( -(G-1)·P_in / (G·P_sat) )
     *
     * Solved by fixed-point iteration.
     */
    if (P_sat_mW < 1e-9 || P_in_mW < 1e-9) return G0_linear;

    /* Newton-Raphson on f(G) = ln(G/G0) + (G-1)·P_in/(G·P_sat) = 0 */
    double G = G0_linear;
    for (int iter = 0; iter < 20; iter++) {
        double ratio = P_in_mW / P_sat_mW;
        double G_minus_1_over_G = (G - 1.0) / G;
        double f   = log(G / G0_linear) + G_minus_1_over_G * ratio;
        double fp  = 1.0 / G + ratio / (G * G);
        double dG  = -f / fp;
        G += dG;
        if (fabs(dG) < 1e-6) break;
    }
    return G < 1.0 ? 1.0 : G;
}

double edfa_gain_db_saturated(double G0_db, double P_in_dBm,
                               double P_sat_dBm)
{
    double G0_lin = pow(10.0, G0_db / 10.0);
    double P_in_mW = pow(10.0, P_in_dBm / 10.0);
    double P_sat_mW = pow(10.0, P_sat_dBm / 10.0);
    double G_lin = edfa_gain_saturated(G0_lin, P_in_mW, P_sat_mW);
    return 10.0 * log10(G_lin);
}

double edfa_ase_power(double G_linear, double n_sp, double h,
                       double nu_THz, double bandwidth_GHz)
{
    /* P_ASE = n_sp·h·ν·(G-1)·Δν
     *
     * Two polarization modes: factor of 2 is sometimes included.
     * P_ASE = 2·n_sp·h·ν·(G-1)·Δν (both polarizations)
     */
    (void)h;
    double nu_Hz = nu_THz * 1e12;
    double bw_Hz = bandwidth_GHz * 1e9;
    return 2.0 * n_sp * H_PLANCK * nu_Hz * (G_linear - 1.0) * bw_Hz;
}

double edfa_ase_power_dbm(double G_db, double n_sp,
                            double wavelength_nm, double bandwidth_nm)
{
    double G_lin  = pow(10.0, G_db / 10.0);
    double nu_Hz   = C_VACUUM / (wavelength_nm * 1e-9);
    double bw_Hz   = C_VACUUM * bandwidth_nm / (wavelength_nm * wavelength_nm * 1e-9);

    double P_ase_W = 2.0 * n_sp * H_PLANCK * nu_Hz * (G_lin - 1.0) * bw_Hz;
    return 10.0 * log10(P_ase_W * 1000.0);  /* W → dBm */
}

double edfa_noise_figure(double n_sp)
{
    /* NF = 2·n_sp (in the high gain limit)
     * NF_dB = 10·log10(2·n_sp)
     */
    return 10.0 * log10(2.0 * n_sp);
}

double edfa_n_sp(double noise_figure_db)
{
    /* n_sp = (10^(NF/10)) / 2 */
    return pow(10.0, noise_figure_db / 10.0) / 2.0;
}

double osnr_after_N_amplifiers(double P_sig_dBm, double NF_db, double N_span,
                                 double h, double nu_THz, double bw_nm)
{
    /* OSNR after N amplifiers (each with same gain = span loss):
     *
     * OSNR = P_sig / (N · P_ASE_per_amp)
     *
     * P_ASE_per_amp = 10^(NF/10) · h·ν · B_ref
     * B_ref = bandwidth corresponding to 0.1 nm at given wavelength.
     */
    (void)h;
    double P_sig_W = pow(10.0, P_sig_dBm / 10.0) * 1e-3;

    /* Reference bandwidth for OSNR: 0.1 nm → 12.5 GHz at 1550 nm */
    double bw_ref_Hz = 12.5e9;  /* 0.1 nm ≈ 12.5 GHz at 1550 nm */
    (void)bw_nm;

    double nu_Hz = nu_THz * 1e12;
    double NF_linear = pow(10.0, NF_db / 10.0);
    double P_ASE_per_amp = NF_linear * H_PLANCK * nu_Hz * bw_ref_Hz;

    double P_ASE_total = N_span * P_ASE_per_amp;
    if (P_ASE_total < 1e-20) return 100.0;

    double osnr_lin = P_sig_W / P_ASE_total;
    return 10.0 * log10(osnr_lin);
}

double edfa_optimal_span_gain(double span_loss_dB, double NF_db,
                               double P_sig_max_dBm)
{
    /* In a multi-span system, each EDFA gain roughly compensates one span loss.
     * Optimal gain ≈ span_loss_dB, but nonlinear effects may suggest
     * slightly different launch power.
     */
    (void)NF_db; (void)P_sig_max_dBm;
    return span_loss_dB;
}

void edfa_spectrum_init(EDFASpectrum *spec, double *wl_nm, int N)
{
    if (!spec || !wl_nm) return;

    spec->wavelengths_nm = (double*)malloc((size_t)N * sizeof(double));
    spec->gain_cross_section = (double*)malloc((size_t)N * sizeof(double));
    spec->absorption_cross_section = (double*)malloc((size_t)N * sizeof(double));
    if (!spec->wavelengths_nm || !spec->gain_cross_section
        || !spec->absorption_cross_section) {
        free(spec->wavelengths_nm);
        free(spec->gain_cross_section);
        free(spec->absorption_cross_section);
        return;
    }

    spec->N_points = N;

    /* Typical Giles parameters for EDFA (alumino-silicate host) */
    for (int i = 0; i < N; i++) {
        spec->wavelengths_nm[i] = wl_nm[i];

        /* Approximate cross-sections based on wavelength */
        double wl = wl_nm[i];
        /* Gain cross-section peaks around 1530 nm */
        if (wl >= 1525.0 && wl <= 1535.0)
            spec->gain_cross_section[i] = 4.5e-25;  /* m^2 */
        else if (wl > 1535.0 && wl <= 1565.0)
            spec->gain_cross_section[i] = 2.5e-25;
        else
            spec->gain_cross_section[i] = 1.0e-25;

        /* Absorption peaks around 1530 nm (stronger) */
        if (wl >= 1525.0 && wl <= 1535.0)
            spec->absorption_cross_section[i] = 4.0e-25;
        else
            spec->absorption_cross_section[i] = 1.5e-25;
    }
}

double edfa_gain_at_wavelength(const EDFASpectrum *spec, double wl_nm,
                                double N2, double N_total,
                                double Gamma_s, double L_m)
{
    /* Gain coefficient at specific wavelength:
     *
     * g(λ) = Γ_s(λ)·[σ_e(λ)·N2 - σ_a(λ)·N1]
     *       = Γ_s·[σ_e·N2 - σ_a·(N_total - N2)]
     *
     * G(λ) = exp(g(λ)·L)
     */
    if (!spec) return 0.0;

    /* Find closest wavelength */
    int idx = 0;
    double min_diff = 1e6;
    for (int i = 0; i < spec->N_points; i++) {
        double diff = fabs(spec->wavelengths_nm[i] - wl_nm);
        if (diff < min_diff) { min_diff = diff; idx = i; }
    }

    double sigma_e = spec->gain_cross_section[idx];
    double sigma_a = spec->absorption_cross_section[idx];
    double N1 = N_total - N2;

    double g = Gamma_s * (sigma_e * N2 - sigma_a * N1);
    return exp(g * L_m);
}

/* ========================================================================
 * OPTICAL FILTERS
 * ======================================================================== */

double optical_filter_transfer(double freq_GHz, double center_GHz,
                                double bw_3dB_GHz, double order_m)
{
    /* Super-Gaussian filter:
     *
     * H(f) = exp( -ln(2) · ((f-f0)/(Δf/2))^(2m) )
     *
     * At f-f0 = Δf/2, H = 1/2 (3 dB point).
     */
    double x = (freq_GHz - center_GHz) / (bw_3dB_GHz * 0.5);
    return exp(-log(2.0) * pow(fabs(x), 2.0 * order_m));
}

void optical_filter_apply(OpticalSpectrum *spec, double center_freq_THz,
                           double bw_3dB_GHz, double order_m)
{
    if (!spec || !spec->spectrum) return;

    int N = spec->N;
    for (int i = 0; i < N; i++) {
        double f;
        if (i <= N/2)
            f = (double)i * spec->df;
        else
            f = ((double)i - (double)N) * spec->df;

        double H = optical_filter_transfer(f, center_freq_THz,
                                            bw_3dB_GHz, order_m);
        spec->spectrum[i] *= H;
    }
}

double fbg_reflectivity(double wavelength_nm, double bragg_wavelength_nm,
                         double delta_n, double grating_length_mm,
                         int N_periods)
{
    /* FBG peak reflectivity:
     *
     * R_max = tanh^2(π·δn·L·η/λ_B)
     *
     * where η ≈ 0.8 is the overlap factor (fraction of power in core).
     * N_periods = L/Λ, Λ = λ_B/(2·n_eff)
     */
    double eta = 0.8;
    double L = grating_length_mm * 1e-3;  /* mm → m */
    double lambda_B = bragg_wavelength_nm * 1e-9;

    /* Detuning factor */
    double delta = fabs(wavelength_nm - bragg_wavelength_nm)
                   / bragg_wavelength_nm;

    /* Effective coupling coefficient */
    double kappa = M_PI * delta_n * eta / lambda_B;

    /* Reflectivity spectrum */
    double sigma = kappa * kappa - (2.0 * M_PI * delta / lambda_B)
                   * (2.0 * M_PI * delta / lambda_B);

    if (sigma > 0.0) {
        double gamma = sqrt(sigma);
        double num = sinh(gamma * L) * sinh(gamma * L);
        double denom = cosh(gamma * L) * cosh(gamma * L)
                       - delta * delta / (kappa * kappa);
        if (denom < 1e-20) return 1.0;
        return num / denom;
    } else {
        double gamma = sqrt(-sigma);
        double num = sin(gamma * L) * sin(gamma * L);
        double denom = cos(gamma * L) * cos(gamma * L)
                       - delta * delta / (kappa * kappa);
        if (denom < 1e-20) return 0.0;
        return num / denom;
    }
}

double fbg_bandwidth(double bragg_wavelength_nm, double delta_n,
                      int N_periods)
{
    /* FBG 3-dB bandwidth (approximate):
     *
     * Δλ ≈ λ_B^2 · √(κ^2 + (π/L)^2) / (π·n_eff)
     *
     * where κ ≈ π·δn·η/λ_B
     */
    double lambda_B = bragg_wavelength_nm * 1e-9;
    double eta = 0.8;
    double kappa = M_PI * delta_n * eta / lambda_B;
    double L = (double)N_periods * lambda_B / (2.0 * 1.45);  /* Approximate L */

    double gamma = sqrt(kappa * kappa + (M_PI / L) * (M_PI / L));
    return lambda_B * lambda_B * gamma / (M_PI * 1.45) * 1e9;  /* m → nm */
}

double awg_channel_transfer(double freq_GHz, int channel_num,
                             double channel_spacing_GHz,
                             double bw_per_channel_GHz)
{
    /* AWG channel transfer (Gaussian apodization):
     *
     * H_ch(f) = exp[ -ln(2) · ((f - ch·Δf) / (BW/2))^2 ]
     */
    double center = (double)channel_num * channel_spacing_GHz;
    double x = (freq_GHz - center) / (bw_per_channel_GHz * 0.5);
    return exp(-log(2.0) * x * x);
}

double awg_fsr(double channel_spacing_GHz, int N_channels)
{
    /* Free spectral range = N_channels × channel_spacing */
    return channel_spacing_GHz * (double)N_channels;
}

double filter_insertion_loss(double P_in_mW, double P_out_mW)
{
    if (P_in_mW < 1e-12) return 0.0;
    return 10.0 * log10(P_out_mW / P_in_mW);
}

/* ========================================================================
 * PASSIVE COMPONENTS
 * ======================================================================== */

void coupler_3dB(ComplexField E1_in, ComplexField E2_in,
                  ComplexField *E1_out, ComplexField *E2_out)
{
    /* 3-dB coupler (50/50 splitter):
     *
     * [E1_out; E2_out] = 1/√2 · [1 i; i 1] · [E1_in; E2_in]
     */
    double inv_sqrt2 = 1.0 / sqrt(2.0);
    if (E1_out) *E1_out = inv_sqrt2 * (E1_in + I * E2_in);
    if (E2_out) *E2_out = inv_sqrt2 * (I * E1_in + E2_in);
}

void directional_coupler(ComplexField E1_in, ComplexField E2_in,
                          double kappa,
                          ComplexField *E1_out, ComplexField *E2_out)
{
    /* Directional coupler with coupling ratio κ:
     *
     * [E1_out] = [ cos(φ)   -i·sin(φ)] [E1_in]
     * [E2_out]   [-i·sin(φ)  cos(φ)] [E2_in]
     *
     * where φ = arcsin(√κ), κ is power coupling ratio (0 ≤ κ ≤ 1)
     */
    double t = sqrt(1.0 - kappa);  /* Transmission coefficient */
    double s = sqrt(kappa);         /* Coupling coefficient */

    if (E1_out) *E1_out = t * E1_in - I * s * E2_in;
    if (E2_out) *E2_out = -I * s * E1_in + t * E2_in;
}

void optical_circulator(ComplexField E1, ComplexField E2, ComplexField E3,
                         ComplexField *E_out1, ComplexField *E_out2,
                         ComplexField *E_out3, double insertion_loss_dB)
{
    /* 3-port circulator: 1→2, 2→3, 3→1
     * With insertion loss:
     */
    double loss_lin = pow(10.0, -insertion_loss_dB / 10.0);
    double atten = sqrt(loss_lin);

    if (E_out1) *E_out1 = atten * E3;   /* Port 3 → Port 1 */
    if (E_out2) *E_out2 = atten * E1;   /* Port 1 → Port 2 */
    if (E_out3) *E_out3 = atten * E2;   /* Port 2 → Port 3 */
}

double voa_transfer(double attenuation_dB, ComplexField E_in,
                     ComplexField *E_out)
{
    double loss_lin = pow(10.0, -attenuation_dB / 10.0);
    double atten = sqrt(loss_lin);
    if (E_out) *E_out = atten * E_in;
    return attenuation_dB;
}
