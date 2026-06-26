/**
 * wdm_awg.c — Arrayed Waveguide Grating Implementation (L2, L3, L4, L5, L6)
 *
 * Provides complete AWG design, analysis, and spectral simulation.
 * Implements the AWG grating equation, free spectral range computation,
 * channel wavelength mapping, and Monte Carlo phase-error crosstalk.
 *
 * The AWG is the fundamental wavelength router in DWDM: it separates
 * (demultiplexes) or combines (multiplexes) multiple wavelength channels
 * using constructive/destructive interference from a phased array of
 * optical waveguides.
 *
 * Physical principle: phased-array antenna in the optical domain.
 *
 * Design flow (Smit & van Dam, 1996):
 *   1. Choose grating order m to place all channels in one FSR
 *   2. Compute path-length increment ΔL = m * λ_c / n_eff
 *   3. Adjust slab radius for desired channel spacing
 *
 * References:
 *   - Smit & van Dam, IEEE JSTQE, 1996
 *   - Dragone, IEEE PTL, 1991
 *   - Okamoto, "Fundamentals of Optical Waveguides", 2nd ed. (2006), Ch. 9
 */

#include "wdm_awg.h"
#include <math.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>

/* =========================================================================
 * AWG Grating Equation (L3, L4)
 * ========================================================================= */

double awg_grating_output_angle(double lambda_nm, double n_eff,
                                 int grating_order,
                                 double waveguide_pitch_um,
                                 double theta_in_rad)
{
    /* Grating equation for AWG:
     *
     *   n_eff * d_a * (sin θ_in + sin θ_out) = m * λ
     *
     * Solved for θ_out:
     *   sin θ_out = (m * λ / (n_eff * d_a)) - sin θ_in
     *   θ_out = arcsin(min(1, max(-1, ...)))
     *
     * d_a = waveguide_pitch_um (waveguide spacing at slab interface)
     * λ   = lambda_nm (wavelength in vacuum, nm)
     * m   = grating_order
     * n_eff = effective index of slab waveguide
     *
     * For the central wavelength λ_c and θ_in = 0:
     *   sin θ_out = m * λ_c / (n_eff * d_a)
     *
     * Check: typical AWG: d_a=15 μm, n_eff=1.45, m=30, λ=1550 nm
     *   sin θ_out = 30 * 1.55 / (1.45 * 15) = 30*1.55/21.75 = 2.14 > 1
     *   → This tells us m must be smaller, or d_a larger.
     *   For m=10: sin θ_out = 10*1.55/21.75 = 0.713 → θ_out = 45.5°
     *   More practical: d_a=5 μm, m=1: sin θ_out = 1.55/7.25 = 0.214
     *
     * In practice, AWG designs use higher grating orders (30-100) and
     * small angular separations between channels (~0.01°).
     */

    if (waveguide_pitch_um <= 0.0 || n_eff <= 0.0)
        return 0.0;

    /* Convert wavelength to μm for dimensional consistency */
    double lambda_um = lambda_nm * 1e-3;
    double argument = (grating_order * lambda_um) / (n_eff * waveguide_pitch_um)
                      - sin(theta_in_rad);

    if (argument > 1.0) argument = 1.0;
    if (argument < -1.0) argument = -1.0;

    return asin(argument);
}

double awg_angular_dispersion(double lambda_nm, double n_g,
                               int grating_order,
                               double waveguide_pitch_um,
                               double theta_out_rad)
{
    (void)lambda_nm; /* wavelength affects cos(theta_out) indirectly */
    /* Angular dispersion: dθ/dλ = m / (n_g * d_a * cos θ_out)
     *
     * Derived by differentiating the grating equation:
     *   d/dλ [n_eff * d_a * (sin θ_in + sin θ_out)] = d/dλ [m * λ]
     *   n_g * d_a * cos θ_out * (dθ_out/dλ) = m
     *   → dθ_out/dλ = m / (n_g * d_a * cos θ_out)
     *
     * where n_g = n_eff - λ * dn_eff/dλ is the group index.
     *
     * This tells us how much the output angle changes per unit
     * wavelength — critical for determining channel spacing
     * at the output waveguide array.
     */

    if (waveguide_pitch_um <= 0.0 || n_g <= 0.0) return 0.0;

    double cos_theta = cos(theta_out_rad);

    if (fabs(cos_theta) < 1e-10) return 0.0;

    return (grating_order) / (n_g * waveguide_pitch_um * cos_theta)
           * 1e-3; /* convert λ from nm to μm → rad/nm */
}

void awg_free_spectral_range(double center_wl_nm, double n_eff, double n_g,
                              int grating_order,
                              double *fsr_nm, double *fsr_ghz)
{
    /* Free Spectral Range (FSR) — the wavelength/frequency interval
     * after which the grating diffraction pattern repeats.
     *
     * In wavelength domain:
     *   Δλ_FSR = λ / m * (n_eff / n_g)
     *
     * In frequency domain:
     *   Δν_FSR = c / (n_g * ΔL)
     *   where ΔL = m * λ_c / n_eff is the path-length increment.
     *
     * Alternatively:
     *   Δν_FSR = Δν_ch * N_ch_max
     *
     * where N_ch_max = n_eff * d_a / (m * Δx) (max channels in FSR).
     *
     * The FSR must be larger than N_ch * Δλ_ch to avoid
     * overlapping diffraction orders. Design rule:
     *   N_ch_max ≥ N_desired * 1.5  (safety margin)
     */

    if (!fsr_nm || !fsr_ghz || grating_order <= 0) return;

    if (n_g <= 0.0 || n_eff <= 0.0) {
        *fsr_nm = 0.0;
        *fsr_ghz = 0.0;
        return;
    }

    /* Wavelength-domain FSR */
    double lambda_um = center_wl_nm * 1e-3;
    *fsr_nm = center_wl_nm / (double)grating_order * (n_eff / n_g);

    /* Frequency-domain FSR using the relationship:
     * Δν ≈ (c / λ²) * Δλ   for narrow bandwidth
     * More precisely: Δν = c * Δλ / λ²
     *
     * Check: λ=1550 nm, m=30, n_eff/n_g≈1:
     *   Δλ = 1550/30 = 51.7 nm
     *   Δν = 3e17 nm/s * 51.7 nm / (1550² nm²) ≈ 6.45 THz
     *
     * Alternative direct computation:
     *   Δν = c / (n_g * ΔL) where ΔL = m * λ / n_eff
     *   Δν [THz] = c[μm/s] / (n_g * ΔL[μm]) / 1e12
     *             = 2.99792458e14 / (n_g * ΔL) / 1e12
     *             = 299.792 / (n_g * ΔL) [THz]
     */
    double delta_L_um = grating_order * lambda_um / n_eff; /* path-length inc */
    if (delta_L_um > 0.0) {
        *fsr_ghz = 299.792458 / (n_g * delta_L_um) * 1e3; /* THz to GHz */
    } else {
        *fsr_ghz = 0.0;
    }
}

/* =========================================================================
 * AWG Design (L5, L6)
 * ========================================================================= */

int awg_design(double channel_spacing_ghz, int num_channels,
               double center_wl_nm, double n_eff, double n_g,
               awg_params_t *params)
{
    /* Design AWG geometry for target channel spacing and count.
     *
     * Design steps:
     *
     * 1. Choose grating order m:
     *    We need N channels in one FSR with margin.
     *    FSR_ghz ≥ N_channels * spacing_ghz * 1.5
     *
     *    From FSR = c / (n_g * ΔL) and ΔL = m * λ / n_eff:
     *    FSR = c * n_eff / (n_g * m * λ)
     *    → m ≤ c * n_eff / (n_g * λ * N * spacing * 1.5)
     *
     * 2. Compute ΔL = m * λ_c / n_eff
     *
     * 3. Compute slab radius R from output waveguide pitch and channel spacing.
     *    Linear dispersion at output: dx/dλ = R * dθ/dλ
     *    Channel spacing: Δx = dx/dλ * Δλ = R * m * Δλ / (n_g * d_a)
     *    → R = Δx * n_g * d_a / (m * Δλ)
     *
     *    where Δλ = (λ²/c) * channel_spacing_ghz * 1e-9
     *
     * The input parameters must include pre-filled values for:
     *   - num_array_waveguides
     *   - waveguide_pitch_um
     *   - waveguide_width_um, waveguide_height_um
     *   - n_eff, n_g
     */

    if (!params) return WDM_ERR_NULL_PTR;
    if (channel_spacing_ghz <= 0.0 || num_channels < 1 || center_wl_nm <= 0.0)
        return WDM_ERR_INVALID_PARAM;
    if (n_eff <= 0.0 || n_g <= 0.0) return WDM_ERR_INVALID_PARAM;

    double lambda_um = center_wl_nm * 1e-3;

    /* Step 1: Choose grating order.
     * Max channels in one FSR with 1.5x margin:
     * m_max = c * n_eff / (n_g * λ * N * spacing * 1.5)
     *
     * Compute in consistent units:
     * c = 2.99792458e8 m/s = 2.99792458e14 μm/s
     * λ in μm, spacing in GHz = 1e9 Hz
     *
     * FSR(Hz) = c / (n_g * m * λ / n_eff) = c * n_eff / (n_g * m * λ)
     *
     * Require FSR ≥ N * spacing * 1.5:
     * c * n_eff / (n_g * m * λ) ≥ N * spacing * 1.5
     * m ≤ c * n_eff / (n_g * λ * N * spacing * 1.5)
     */
    double c_um_s = 2.99792458e14;
    double spacing_hz = channel_spacing_ghz * 1.0e9;
    double fsr_target_hz = num_channels * spacing_hz * 1.5;
    double m_max = c_um_s * n_eff / (n_g * lambda_um * fsr_target_hz);

    int m = (int)floor(m_max);
    if (m < 1) m = 1;
    if (m > 500) m = 500; /* practical upper bound */
    params->grating_order = m;
    params->num_output_ports = num_channels;

    /* Step 2: Path-length increment ΔL */
    params->length_increment_um = awg_length_increment(lambda_um, n_eff,
                                                        params->grating_order);

    /* Step 3: Slab radius R.
     * Output waveguide pitch: use waveguide_pitch_um if set,
     * otherwise estimate from waveguide_width_um.
     */
    double dx_um = params->waveguide_pitch_um;
    if (dx_um <= 0.0) {
        dx_um = params->waveguide_width_um * 2.5; /* typical pitch = 2.5x width */
    }
    if (dx_um <= 0.0) dx_um = 10.0; /* default 10 μm */

    /* Wavelength difference per channel:
     * Δλ = (λ²/c) * Δν  [nm]
     * Δλ[nm] = (λ[nm]² / (3e17 nm/s)) * Δν[GHz] * 1e9
     *         = λ² * Δν_GHz / 3e8
     */
    double dlambda_nm = center_wl_nm * center_wl_nm * channel_spacing_ghz
                        / (WDM_C0 * 1e-9); /* c in nm/s = 2.9979e17 */

    /* Angular dispersion: dθ/dλ = m / (n_g * d_a)
     * Position dispersion: dx/dλ = R * dθ/dλ = R * m / (n_g * d_a)
     * Channel spacing: dx = (dx/dλ) * dλ = R * m * dλ / (n_g * d_a)
     * Therefore: R = dx * n_g * d_a / (m * dλ)
     */
    double d_a = params->waveguide_pitch_um;
    if (d_a <= 0.0) d_a = dx_um; /* fallback */
    double R_um = dx_um * n_g * d_a / (m * dlambda_nm * 1e-3);
    /* dlambda converted to μm: dlambda_nm * 1e-3 → μm */

    /* Ensure reasonable slab radius (typical 2000-20000 μm) */
    if (R_um < 500.0) R_um = 500.0;
    if (R_um > 50000.0) R_um = 50000.0;
    params->slab_radius_um = R_um;

    /* Set reasonable defaults for missing parameters */
    if (params->num_array_waveguides < 10)
        params->num_array_waveguides = 80; /* typical 40-400 */
    if (params->delta_n <= 0.0)
        params->delta_n = 0.0075; /* 0.75% index contrast */

    return WDM_OK;
}

double awg_length_increment(double center_wl_um, double n_eff,
                             int grating_order)
{
    /* ΔL = m * λ_c / n_eff
     *
     * This is the fundamental AWG design parameter: each waveguide
     * in the array is longer than its predecessor by exactly ΔL.
     * This creates a linear phase progression that, combined with
     * the slab star-coupler geometry, maps each wavelength to a
     * different output waveguide.
     *
     * Phase accumulation per waveguide: Δφ = 2π * n_eff * ΔL / λ
     * At λ=λ_c: Δφ = 2π * m → all waveguides are in phase →
     *          constructive interference → focused at central output port.
     * At λ≠λ_c: Δφ ≠ 2πm → phase gradient → beam steers to different port.
     */
    if (n_eff <= 0.0 || grating_order <= 0) return 0.0;
    return (double)grating_order * center_wl_um / n_eff;
}

int awg_channel_wavelengths(const awg_params_t *params,
                             double center_wl_nm,
                             double *channel_wl_nm)
{
    /* Compute the center wavelength for each output port.
     *
     * For an AWG with linear dispersion:
     *   λ_i = λ_c + (i - (N-1)/2) * Δλ_ch
     *
     * where λ_c is the "center" wavelength (usually at the central port).
     * Port indices 0..N-1 map monotonically to wavelengths.
     *
     * The channel spacing Δλ_ch is derived from the position dispersion:
     *   Δλ_ch = n_g * d_a * dx / (m * R)
     */

    if (!params || !channel_wl_nm) return WDM_ERR_NULL_PTR;
    if (params->num_output_ports < 1) return WDM_ERR_INVALID_PARAM;

    int N = params->num_output_ports;
    int m = params->grating_order;
    double R = params->slab_radius_um;
    double d_a = params->waveguide_pitch_um;
    double n_g = params->n_g;

    if (R <= 0.0 || d_a <= 0.0 || n_g <= 0.0 || m <= 0) {
        /* Cannot compute — fill with center wavelength */
        for (int i = 0; i < N; i++) channel_wl_nm[i] = center_wl_nm;
        return WDM_ERR_INVALID_PARAM;
    }

    /* Wavelength spacing: Δλ = n_g * d_a * dx / (m * R)
     * Assume output waveguide pitch = d_a (typical)
     */
    double dx = d_a; /* output waveguide pitch */
    double dlambda_um = n_g * d_a * dx / (m * R);
    double dlambda_nm = dlambda_um * 1e3;

    for (int i = 0; i < N; i++) {
        double offset = (double)(i - (N - 1) / 2.0);
        channel_wl_nm[i] = center_wl_nm + offset * dlambda_nm;
    }

    return WDM_OK;
}

/* =========================================================================
 * AWG Spectral Response (L3, L5, L6)
 * ========================================================================= */

int awg_spectral_response(const awg_params_t *params,
                           int output_port,
                           const double *wl_nm,
                           int n_wavelengths,
                           double *response_db)
{
    /* Compute the AWG spectral response at a given output port.
     *
     * The field at output port x_port is the far-field diffraction
     * pattern of the waveguide array aperture:
     *
     *   E(x_port, λ) = Σ_k A_k * exp(j * φ_k(λ))
     *                        * exp(j * 2π * n_s * x_port * x_k / (λ * R))
     *
     * where:
     *   φ_k = 2π * n_eff * L_k / λ   (phase accumulated in waveguide k)
     *   L_k = L_0 + k * ΔL          (length of waveguide k)
     *   A_k = apodization amplitude  (Gaussian for coupling efficiency)
     *   x_k = k * d_a                (aperture position of waveguide k)
     *
     * The output intensity: I(λ) = |E|²
     *
     * For an ideal AWG, the phase progression creates a wavelength-
     * dependent beam that focuses at the output waveguide whose
     * position corresponds to the wavelength.
     */

    if (!params || !wl_nm || !response_db) return WDM_ERR_NULL_PTR;
    if (n_wavelengths < 1) return WDM_ERR_INVALID_PARAM;

    int N_wg = params->num_array_waveguides;
    double d_a = params->waveguide_pitch_um;
    double R = params->slab_radius_um;
    double n_eff = params->n_eff;
    double delta_L = params->length_increment_um;

    if (N_wg < 1 || d_a <= 0.0 || R <= 0.0 || n_eff <= 0.0) {
        for (int i = 0; i < n_wavelengths; i++) response_db[i] = -100.0;
        return WDM_ERR_INVALID_PARAM;
    }

    /* Position of the target output waveguide */
    double x_port_um = (output_port - (params->num_output_ports - 1) / 2.0) * d_a;

    for (int iwl = 0; iwl < n_wavelengths; iwl++) {
        double lambda_um = wl_nm[iwl] * 1e-3;

        /* Sum contributions from all array waveguides */
        double E_re = 0.0, E_im = 0.0;

        for (int k = 0; k < N_wg; k++) {
            /* Waveguide position in the aperture */
            double x_k = (k - (N_wg - 1) / 2.0) * d_a;

            /* Phase accumulated in waveguide k:
             * φ_k = 2π * n_eff * k * ΔL / λ  (relative to first waveguide) */
            double phi_k = 2.0 * M_PI * n_eff * k * delta_L / lambda_um;

            /* Far-field propagation phase:
             * ψ_k = 2π * n_eff * x_k * x_port / (λ * R)  [simplified]
             * The slab effective index equals n_eff for simplicity. */
            double psi_k = 2.0 * M_PI * n_eff * x_k * x_port_um
                           / (lambda_um * R);

            /* Gaussian apodization from waveguide mode coupling:
             * A_k = exp(-(x_k/w_apod)²) with w_apod reflecting finite
             * aperture width. */
            double w_apod = (N_wg / 4.0) * d_a;
            if (w_apod <= 0.0) w_apod = d_a;
            double A_k = exp(-(x_k * x_k) / (w_apod * w_apod));

            double total_phase = phi_k + psi_k;
            E_re += A_k * cos(total_phase);
            E_im += A_k * sin(total_phase);
        }

        double intensity = E_re * E_re + E_im * E_im;
        if (intensity <= 0.0) {
            response_db[iwl] = -100.0;
        } else {
            response_db[iwl] = 10.0 * log10(intensity);
        }
    }

    /* Normalize to 0 dB peak */
    double max_db = response_db[0];
    for (int i = 1; i < n_wavelengths; i++) {
        if (response_db[i] > max_db) max_db = response_db[i];
    }
    if (max_db > -99.0) {
        for (int i = 0; i < n_wavelengths; i++) {
            response_db[i] -= max_db;
        }
    }

    return WDM_OK;
}

/* =========================================================================
 * AWG Performance Analysis (L5, L6)
 * ========================================================================= */

int awg_compute_metrics(const awg_params_t *params,
                         double center_wl_nm,
                         awg_metrics_t *metrics)
{
    /* Compute comprehensive AWG performance metrics.
     *
     * Evaluates all key performance indicators from the design
     * parameters without running a full spectral simulation.
     */

    if (!params || !metrics) return WDM_ERR_NULL_PTR;

    int m = params->grating_order;
    double n_eff = params->n_eff;
    double n_g = params->n_g;
    double d_a = params->waveguide_pitch_um;
    double R = params->slab_radius_um;

    /* Channel spacing */
    if (m > 0 && R > 0.0 && d_a > 0.0 && n_g > 0.0) {
        double dx = d_a; /* output waveguide pitch */
        double dlambda_um = n_g * d_a * dx / (m * R);
        double dlambda_nm = dlambda_um * 1e3;
        metrics->channel_spacing_nm = dlambda_nm;
        metrics->channel_spacing_ghz = WDM_C0 * 1e-3 * dlambda_nm
                                       / (center_wl_nm * center_wl_nm);
    } else {
        metrics->channel_spacing_nm = 0.8;
        metrics->channel_spacing_ghz = 100.0;
    }

    /* Free Spectral Range */
    awg_free_spectral_range(center_wl_nm, n_eff, n_g, m,
                            &metrics->fsr_nm, &metrics->fsr_ghz);

    /* Number of channels per FSR */
    if (metrics->channel_spacing_nm > 0.0) {
        metrics->num_channels_fsr = metrics->fsr_nm / metrics->channel_spacing_nm;
    } else {
        metrics->num_channels_fsr = 0.0;
    }

    /* Insertion loss — star coupler loss (main contribution) */
    double aperture_width = params->num_array_waveguides * d_a;
    metrics->insertion_loss_db = awg_star_coupler_loss(
        aperture_width, params->waveguide_width_um,
        R, center_wl_nm * 1e-3, n_eff);
    /* Add waveguide propagation and bend losses */
    metrics->insertion_loss_db += 1.5; /* ~1.5 dB excess */

    /* Crosstalk estimate from standard design */
    metrics->crosstalk_db = 25.0; /* typical AWG: 25-35 dB */
    if (params->num_array_waveguides > 100) metrics->crosstalk_db += 3.0;

    /* Non-uniformity */
    metrics->nonuniformity_db = 1.5; /* typical: 1-3 dB */

    /* 3-dB passband width */
    metrics->passband_3db_ghz = metrics->channel_spacing_ghz * 0.35;
    /* Typically 35-50% of channel spacing */

    /* Chromatic dispersion — from phase response curvature */
    metrics->dispersion_ps_nm = params->length_increment_um / (R * 1e3) * 10.0;
    if (metrics->dispersion_ps_nm < -50.0) metrics->dispersion_ps_nm = -50.0;

    /* Temperature sensitivity */
    if (params->dn_dT > 0.0) {
        metrics->temp_sensitivity_pm_K =
            awg_temperature_sensitivity(center_wl_nm, n_eff, n_g,
                                         params->dn_dT) * 1e3;
    } else {
        metrics->temp_sensitivity_pm_K = 10.0; /* typical ~10 pm/K silica */
    }

    /* Polarization-dependent wavelength shift */
    metrics->pdwavelength_nm = 0.05; /* typical 0.01-0.1 nm */

    return WDM_OK;
}

int awg_phase_error_crosstalk(const awg_params_t *params,
                               double phase_error_rad,
                               int num_trials,
                               double *mean_crosstalk_db,
                               double *worst_crosstalk_db)
{
    /* Monte Carlo analysis of AWG crosstalk from random phase errors.
     *
     * Phase errors arise from manufacturing variations in waveguide
     * width, thickness, or refractive index. These cause each waveguide
     * to have a random phase error δφ_k ~ N(0, σ_φ).
     *
     * The far-field pattern at a wrong output port (crosstalk) is:
     *   I_crosstalk ∝ |Σ A_k * exp(j*δφ_k)|² / N²
     *
     * For small errors: I_xt ≈ σ_φ² / N  (power in "wrong" direction)
     * XT_dB = 10*log10(σ_φ² / N)
     *
     * This runs num_trials Monte Carlo iterations with Gaussian
     * random phase errors and computes the crosstalk from the
     * far-field intensity at non-target ports.
     */

    if (!params || !mean_crosstalk_db || !worst_crosstalk_db)
        return WDM_ERR_NULL_PTR;
    if (num_trials < 1) return WDM_ERR_INVALID_PARAM;

    int N_wg = params->num_array_waveguides;
    if (N_wg < 1) return WDM_ERR_INVALID_PARAM;

    /* Use a simple pseudo-random generator (no external dependency) */
    unsigned int seed = 12345;

    double sum_xt_db = 0.0;
    double worst_xt_db = -1000.0;

    for (int t = 0; t < num_trials; t++) {
        /* Generate random phases */
        double E_re = 0.0, E_im = 0.0;
        for (int k = 0; k < N_wg; k++) {
            /* Box-Muller for Gaussian random phase */
            double u1 = (double)((seed = seed * 1103515245 + 12345) & 0x7fffffff)
                        / 0x7fffffff;
            double u2 = (double)((seed = seed * 1103515245 + 12345) & 0x7fffffff)
                        / 0x7fffffff;
            double r = sqrt(-2.0 * log(u1 + 1e-15));
            double theta = 2.0 * M_PI * u2;
            double dphi = phase_error_rad * r * cos(theta);

            E_re += cos(dphi);
            E_im += sin(dphi);
        }

        /* Far-field intensity at wrong port (no phase matching):
         * Total power is N² with all phases aligned, so the leakage
         * fraction is the misalignment factor. */
        double intensity = (E_re * E_re + E_im * E_im);
        double crosstalk_linear = intensity / (double)(N_wg * N_wg);
        /* Normalize: aligned gives intensity = N² → crosstalk = 1/N²
         * (negligible); misaligned gives partial cancellation */

        double xt_db = 10.0 * log10(crosstalk_linear + 1e-20);

        sum_xt_db += xt_db;
        if (xt_db > worst_xt_db) worst_xt_db = xt_db;
    }

    *mean_crosstalk_db = sum_xt_db / num_trials;
    *worst_crosstalk_db = worst_xt_db;
    return WDM_OK;
}

double awg_temperature_sensitivity(double center_wl_nm,
                                    double n_eff, double n_g,
                                    double dn_dT)
{
    (void)n_eff; /* n_eff used in full thermo-optic model, simplified here */
    /* Temperature sensitivity of AWG channel wavelength.
     *
     * dλ/dT = λ * (1/n_eff) * (dn_eff/dT)  [dominant term]
     *       ≈ λ * dn_dT / n_g
     *
     * The main mechanism is thermo-optic effect in silica:
     * dn/dT ≈ 1.0 × 10⁻⁵ / K for silica at 1550 nm.
     *
     * This gives dλ/dT ≈ 1550 nm * 1e-5 / 1.45 ≈ 0.011 nm/K
     *                                              = 11 pm/K
     *
     * Thermal expansion of the substrate also contributes
     * but is typically an order of magnitude smaller.
     *
     * For athermal AWG designs, materials with negative dn/dT
     * (e.g., polymers) compensate the positive silica dn/dT.
     */

    if (n_g <= 0.0) return 0.0;
    return center_wl_nm * dn_dT / n_g;
}

double awg_star_coupler_loss(double aperture_width_um,
                              double waveguide_width_um,
                              double slab_radius_um,
                              double center_wl_um,
                              double n_slab)
{
    (void)center_wl_um; /* used in wavelength-dependent diffraction, simplified */
    (void)n_slab;       /* slab index used in full overlap integral */
    /* Star coupler coupling loss from mode mismatch.
     *
     * The far-field pattern of the array aperture overlaps
     * with the output waveguide mode. The coupling efficiency
     * is the overlap integral:
     *
     * η = |∫ E_aperture(x) * E_wg*(x) dx|²
     *
     * For Gaussian modes:
     *   Loss (dB) ≈ -10*log10( (w_aperture² + w_wg²) / (w_aperture * w_wg) )
     *              + truncation loss from finite aperture.
     *
     * The main loss comes from the truncated Gaussian aperture:
     * only the central part of the far-field pattern is captured.
     *
     * Approximate formula (Okamoto, Ch. 9):
     *   Loss ≈ 4.34 * ( (aperture_width / (2*w0))² * (1 - exp(-(N*d_a)²/(2*w0²))) )
     *   where w0 is the Gaussian mode field radius.
     */

    if (slab_radius_um <= 0.0 || waveguide_width_um <= 0.0)
        return 0.0;

    /* Mode field radius in slab (approximate) */
    double w0 = waveguide_width_um * 1.2; /* slightly larger than core */

    /* Truncation ratio: aperture half-width / mode radius */
    double truncation = (aperture_width_um / 2.0) / w0;

    /* Coupling loss from Gaussian mode overlap */
    double w_in = w0;
    double w_out = waveguide_width_um / 2.0;
    double mode_overlap_loss = 10.0 * log10(
        (w_in * w_in + w_out * w_out) / (2.0 * w_in * w_out));

    if (mode_overlap_loss < 0.0) mode_overlap_loss = 0.0;

    /* Truncation loss: power in Gaussian tails beyond aperture */
    double truncation_loss = exp(-truncation * truncation);
    double truncation_loss_db = -10.0 * log10(1.0 - truncation_loss + 1e-10);
    if (truncation_loss_db < 0.0) truncation_loss_db = 0.0;
    if (truncation_loss_db > 10.0) truncation_loss_db = 10.0;

    return mode_overlap_loss + truncation_loss_db + 0.5; /* 0.5 dB excess */
}
