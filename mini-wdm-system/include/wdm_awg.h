/**
 * wdm_awg.h — Arrayed Waveguide Grating Design and Simulation (L2, L3, L4, L6)
 *
 * Arrayed Waveguide Grating (AWG) is the workhorse wavelength demultiplexer
 * for DWDM systems. It uses an array of waveguides with linearly increasing
 * length to create wavelength-dependent phase shifts, achieving spatial
 * separation of different wavelengths.
 *
 * Key physics: phased-array antenna in the optical domain.
 *
 * Design equations:
 *   Grating:  d_a * (sin θ_in + sin θ_out) = m * λ / n_eff
 *   FSR:      Δλ_FSR = λ * n_g / (m * n_eff)  [or in frequency]
 *   Channel spacing: Δλ = Δx * d_a / (R * m * n_g / n_eff)
 *
 * References:
 *   - Smit & van Dam, "PHASAR-based WDM-devices: Principles, design
 *     and applications", IEEE JSTQE, 1996
 *   - Takahashi et al., "Arrayed-waveguide grating for WDM",
 *     J. Lightwave Tech., 1995
 *   - Okamoto, "Fundamentals of Optical Waveguides", 2nd ed. (2006), Ch. 9
 *   - Dragone, "An N×N optical multiplexer", IEEE PTL, 1991
 *   - Agrawal, "Fiber-Optic Communication Systems", 5th ed. (2021), Ch. 8.2
 */

#ifndef WDM_AWG_H
#define WDM_AWG_H

#include "wdm_types.h"
#include <stdint.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * AWG Geometric Parameters (L1, L2)
 * ========================================================================= */

/** AWG physical design parameters */
typedef struct {
    /* Waveguide array */
    int      num_array_waveguides; /**< Number of waveguides in the array (typically 40-400) */
    double   waveguide_width_um;   /**< Waveguide core width (μm) */
    double   waveguide_height_um;  /**< Waveguide core height (μm) */
    double   delta_n;              /**< Effective index contrast (core - cladding) */

    /* Array geometry */
    double   length_increment_um;   /**< Constant path length increment ΔL (μm) */
    double   waveguide_pitch_um;    /**< Waveguide spacing at array aperture (μm) */
    double   slab_radius_um;        /**< Focal length of slab waveguide (μm) */

    /* Material */
    double   n_eff;                 /**< Effective refractive index */
    double   n_g;                   /**< Group refractive index */
    double   dn_dT;                 /**< Thermo-optic coefficient (1/°C) */

    /* Grating order */
    int      grating_order;         /**< Diffraction order m */

    /* Port layout */
    int      num_input_ports;       /**< Number of input ports (typically 1 or N for NxN) */
    int      num_output_ports;      /**< Number of output ports */

    /* Manufacturing */
    double   phase_error_sigma_rad; /**< RMS phase error (rad), for non-ideal analysis */
} awg_params_t;

/** AWG performance metrics */
typedef struct {
    double   channel_spacing_ghz;   /**< Channel spacing (GHz) */
    double   channel_spacing_nm;    /**< Channel spacing (nm) */
    double   fsr_ghz;               /**< Free spectral range (GHz) */
    double   fsr_nm;                /**< Free spectral range (nm) */
    double   num_channels_fsr;      /**< Number of channels fitting within one FSR */
    double   insertion_loss_db;     /**< On-chip insertion loss (dB) */
    double   crosstalk_db;          /**< Adjacent channel crosstalk (dB) */
    double   nonuniformity_db;      /**< Output channel non-uniformity (dB) */
    double   passband_3db_ghz;      /**< 3-dB passband width (GHz) */
    double   dispersion_ps_nm;      /**< Chromatic dispersion per channel (ps/nm) */
    double   temp_sensitivity_pm_K; /**< Temperature sensitivity (pm/K) */
    double   pdwavelength_nm;       /**< Polarization-dependent wavelength shift (nm) */
} awg_metrics_t;

/* =========================================================================
 * AWG Gratating Equation (L3, L4)
 * ========================================================================= */

/**
 * Compute the AWG grating equation output angle.
 *
 * AWG grating equation (phased array of N waveguides with phase shift 2πm):
 *   sin(θ_out) = (m * λ / (n_eff * d_a)) - sin(θ_in)
 *
 * where d_a is the waveguide pitch at the output slab interface.
 *
 * @param lambda_nm        Wavelength in vacuum (nm)
 * @param n_eff            Effective index at this wavelength
 * @param grating_order    Diffraction order m
 * @param waveguide_pitch_um Waveguide array pitch d_a (μm)
 * @param theta_in_rad     Input angle (radians)
 * @return Output angle θ_out (radians)
 */
double awg_grating_output_angle(double lambda_nm, double n_eff,
                                 int grating_order,
                                 double waveguide_pitch_um,
                                 double theta_in_rad);

/**
 * Compute the AWG angular dispersion.
 *
 * Angular dispersion: dθ/dλ = m / (n_eff * d_a * cos(θ_out))
 *
 * @param lambda_nm        Wavelength (nm)
 * @param n_g              Group effective index
 * @param grating_order    Diffraction order m
 * @param waveguide_pitch_um Waveguide pitch d_a (μm)
 * @param theta_out_rad    Output angle (radians)
 * @return Angular dispersion dθ/dλ (rad/nm)
 */
double awg_angular_dispersion(double lambda_nm, double n_g,
                               int grating_order,
                               double waveguide_pitch_um,
                               double theta_out_rad);

/**
 * Compute AWG free spectral range.
 *
 * Definition: wavelength/frequency range over which the grating
 * returns to the same diffraction condition.
 *
 * Δλ_FSR = λ / m * (n_eff / n_g)   (wavelength domain)
 * Δν_FSR = c / (n_g * ΔL)           (frequency domain)
 *
 * where ΔL = m * λ_c / n_eff is the path-length increment.
 *
 * @param center_wl_nm     Center wavelength (nm)
 * @param n_eff            Effective index
 * @param n_g              Group refractive index
 * @param grating_order    Diffraction order m
 * @param fsr_nm           [out] FSR in nm
 * @param fsr_ghz          [out] FSR in GHz
 */
void awg_free_spectral_range(double center_wl_nm, double n_eff, double n_g,
                              int grating_order,
                              double *fsr_nm, double *fsr_ghz);

/* =========================================================================
 * AWG Design Functions (L5, L6)
 * ========================================================================= */

/**
 * Design an AWG for given system parameters.
 *
 * Given channel spacing and number of channels, compute the required
 * grating order, length increment, and slab focal length.
 *
 * Design steps (Smit & van Dam, 1996):
 * 1. Choose grating order m to place desired channels in one FSR
 * 2. Compute ΔL = m * λ_c / n_eff
 * 3. Compute slab radius R from channel spacing and output port pitch
 *
 * @param channel_spacing_ghz Desired channel spacing (GHz)
 * @param num_channels       Number of output channels
 * @param center_wl_nm       Center wavelength (nm)
 * @param n_eff              Effective index
 * @param n_g                Group index
 * @param params             [in/out] AWG params (partial filled, computed fields filled)
 * @return WDM_OK on success
 */
int awg_design(double channel_spacing_ghz, int num_channels,
               double center_wl_nm, double n_eff, double n_g,
               awg_params_t *params);

/**
 * Compute AWG channel frequencies for all output ports.
 *
 * The i-th output port receives wavelength λ_i such that:
 *   λ_i = λ_c + i * Δλ   (linear dispersion approximation)
 *
 * More precisely:
 *   λ_i satisfies: grating_eq(λ_i, θ_out_i) at output port position x_i
 *
 * @param params           AWG parameters (after design)
 * @param center_wl_nm     Center wavelength (nm)
 * @param channel_wl_nm    [out] Array of num_output_ports wavelengths (nm)
 * @return WDM_OK on success
 */
int awg_channel_wavelengths(const awg_params_t *params,
                             double center_wl_nm,
                             double *channel_wl_nm);

/**
 * Compute the AWG spectral response at a given output port
 * for a range of input wavelengths.
 *
 * The spectral response follows from the far-field diffraction
 * pattern of the waveguide array aperture:
 *
 * I(λ, x_port) ∝ | Σ A_k * exp(j*φ_k(λ)) * exp(j*2π*x_port*x_k/(λ*R)) |²
 *
 * where φ_k(λ) = 2π * n_eff * L_k / λ is the phase in waveguide k.
 *
 * @param params           AWG parameters
 * @param output_port      Output port index (0-based)
 * @param wl_nm            Array of input wavelengths (nm)
 * @param n_wavelengths    Number of wavelength points
 * @param response_db      [out] Spectral response in dB (normalized to peak)
 * @return WDM_OK on success
 */
int awg_spectral_response(const awg_params_t *params,
                           int output_port,
                           const double *wl_nm,
                           int n_wavelengths,
                           double *response_db);

/* =========================================================================
 * AWG Performance Analysis (L5, L6)
 * ========================================================================= */

/**
 * Compute comprehensive AWG performance metrics.
 *
 * Evaluates channel spacing, FSR, insertion loss, crosstalk,
 * passband width, and non-uniformity.
 *
 * @param params           AWG parameters
 * @param center_wl_nm     Center wavelength (nm)
 * @param metrics          [out] Computed performance metrics
 * @return WDM_OK on success
 */
int awg_compute_metrics(const awg_params_t *params,
                         double center_wl_nm,
                         awg_metrics_t *metrics);

/**
 * Compute AWG crosstalk due to phase errors.
 *
 * Random phase errors in the array waveguides (from manufacturing
 * imperfections) cause crosstalk with RMS amplitude:
 *
 * XT_db = 10*log10(σ_φ² / N)  – approximate formula for small errors.
 *
 * This uses the far-field model with Monte Carlo phase errors.
 *
 * @param params              AWG parameters
 * @param phase_error_rad     RMS phase error (radians)
 * @param num_trials          Number of Monte Carlo trials
 * @param mean_crosstalk_db   [out] Mean crosstalk level (dB)
 * @param worst_crosstalk_db  [out] 99th-percentile worst crosstalk (dB)
 * @return WDM_OK on success
 */
int awg_phase_error_crosstalk(const awg_params_t *params,
                               double phase_error_rad,
                               int num_trials,
                               double *mean_crosstalk_db,
                               double *worst_crosstalk_db);

/**
 * Compute AWG temperature sensitivity.
 *
 * The channel wavelength shifts with temperature due to the
 * thermo-optic effect (dn/dT):
 *
 * dλ/dT = λ * (dn_eff/dT) / n_g
 *
 * @param center_wl_nm     Center wavelength (nm)
 * @param n_eff            Effective index
 * @param n_g              Group index
 * @param dn_dT             Thermo-optic coefficient (typically ~1e-5/K for silica)
 * @return Wavelength shift (nm/K)
 */
double awg_temperature_sensitivity(double center_wl_nm,
                                    double n_eff, double n_g,
                                    double dn_dT);

/**
 * Compute the length increment ΔL needed for a given grating order.
 *
 * ΔL = m * λ_c / n_eff
 *
 * This is the fundamental AWG design equation: each successive waveguide
 * in the array is longer by exactly ΔL, creating a linear phase ramp
 * that disperses wavelengths spatially.
 *
 * @param center_wl_um     Center wavelength (μm)
 * @param n_eff            Effective index
 * @param grating_order    Grating order m
 * @return Length increment ΔL (μm)
 */
double awg_length_increment(double center_wl_um, double n_eff,
                             int grating_order);

/**
 * AWG loss from star coupler (truncated Gaussian aperture).
 *
 * Far-field coupling loss due to finite aperture:
 * Loss ∝ ∫ |F{rect_aperture(x)}|² dx over output waveguide mode
 *
 * @param aperture_width_um  Aperture width (μm)
 * @param waveguide_width_um Output waveguide width (μm)
 * @param slab_radius_um     Slab focal length (μm)
 * @param center_wl_um       Center wavelength (μm)
 * @param n_slab             Slab effective index
 * @return Coupling loss (dB, positive)
 */
double awg_star_coupler_loss(double aperture_width_um,
                              double waveguide_width_um,
                              double slab_radius_um,
                              double center_wl_um,
                              double n_slab);

#ifdef __cplusplus
}
#endif

#endif /* WDM_AWG_H */
