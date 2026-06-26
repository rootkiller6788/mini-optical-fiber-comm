/**
 * wdm_fbg.h — Fiber Bragg Grating Filters for WDM (L2, L3, L4, L6)
 *
 * Fiber Bragg Gratings (FBGs) are periodic perturbations of the refractive
 * index in an optical fiber core. They act as narrowband wavelength-selective
 * reflectors, essential for WDM add-drop multiplexing and dispersion
 * compensation.
 *
 * Key physics:
 *   Bragg condition: λ_B = 2 * n_eff * Λ
 *   Coupled-mode theory governs the reflection/transmission spectra.
 *
 * Apodization profiles suppress side-lobes for better WDM channel isolation.
 *
 * References:
 *   - Erdogan, "Fiber grating spectra", J. Lightwave Tech., 1997
 *   - Kashyap, "Fiber Bragg Gratings", 2nd ed. (2010)
 *   - Agrawal, "Fiber-Optic Communication Systems", 5th ed. (2021), Ch. 8.3
 *   - Othonos & Kalli, "Fiber Bragg Gratings: Fundamentals and Applications" (1999)
 */

#ifndef WDM_FBG_H
#define WDM_FBG_H

#include "wdm_types.h"
#include <stdint.h>
#include <stdbool.h>

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * FBG Geometry and Parameters (L1, L2)
 * ========================================================================= */

/** FBG apodization profile type */
typedef enum {
    FBG_APOD_UNIFORM    = 0,  /**< No apodization (uniform grating) */
    FBG_APOD_GAUSSIAN   = 1,  /**< Gaussian apodization */
    FBG_APOD_RAISED_COS = 2,  /**< Raised-cosine apodization */
    FBG_APOD_TANH       = 3,  /**< Hyperbolic tangent apodization */
    FBG_APOD_SINC       = 4,  /**< Sinc apodization (ideal, truncated) */
    FBG_APOD_BLACKMAN   = 5,  /**< Blackman apodization */
    FBG_APOD_HAMMING    = 6   /**< Hamming apodization */
} fbg_apod_type_t;

/** FBG type by index modulation */
typedef enum {
    FBG_TYPE_UNIFORM   = 0,  /**< Uniform period grating */
    FBG_TYPE_CHIRPED   = 1,  /**< Chirped: period varies linearly */
    FBG_TYPE_APODIZED  = 2,  /**< Apodized: amplitude varies */
    FBG_TYPE_SAMPLED   = 3,  /**< Sampled (superstructure) grating */
    FBG_TYPE_TILTED    = 4,  /**< Tilted (blazed) grating */
    FBG_TYPE_PHASE_SHIFTED = 5, /**< π-phase-shifted grating */
    FBG_TYPE_MOIRE     = 6   /**< Moiré grating (two superimposed periods) */
} fbg_type_t;

/** FBG physical design parameters */
typedef struct {
    fbg_type_t      type;              /**< Grating type */
    fbg_apod_type_t apod_type;         /**< Apodization profile */
    double          bragg_wl_nm;        /**< Bragg wavelength λ_B (nm) */
    double          grating_period_nm;  /**< Grating period Λ (nm) */
    double          grating_length_mm;  /**< Total grating length L (mm) */
    double          n_eff;              /**< Effective refractive index of fiber */
    double          delta_n_dc;         /**< DC index change (average) */
    double          delta_n_ac;         /**< AC index modulation amplitude (peak) */
    double          chirp_nm_per_cm;    /**< Chirp rate (nm/cm) for chirped gratings */
    double          phase_shift_rad;    /**< Phase shift (radians) for π-shifted gratings */
    int             num_periods;        /**< Number of grating periods */
    double          tilt_angle_deg;     /**< Tilt angle for blazed gratings (degrees) */
} fbg_params_t;

/** FBG spectral characteristics */
typedef struct {
    double   bragg_wl_nm;          /**< Center (Bragg) wavelength (nm) */
    double   peak_reflectivity;    /**< Maximum reflectivity (0..1) */
    double   peak_reflectivity_db; /**< Peak reflectivity in dB */
    double   bandwidth_3db_nm;     /**< 3-dB reflection bandwidth (nm) */
    double   bandwidth_20db_nm;    /**< 20-dB reflection bandwidth (nm) */
    double   sidelobe_level_db;    /**< Maximum side-lobe level (dB below peak) */
    double   group_delay_ps;       /**< Peak group delay (ps) */
    double   dispersion_ps_per_nm; /**< Dispersion at Bragg wavelength (ps/nm) */
    double   cladding_mode_loss_db;/**< Short-wavelength loss from cladding modes (dB) */
    double   insertion_loss_db;    /**< Off-resonance insertion loss (dB) */
} fbg_spectrum_t;

/* =========================================================================
 * Bragg Condition & Coupled-Mode Theory (L3, L4)
 * ========================================================================= */

/**
 * Compute the Bragg wavelength from grating period and effective index.
 *
 * λ_B = 2 * n_eff * Λ
 *
 * This is the fundamental resonant condition: forward-propagating mode
 * couples to backward-propagating mode when their wavevectors satisfy
 * k_f - k_b = 2π/Λ.
 *
 * @param n_eff             Effective refractive index
 * @param grating_period_nm Grating period Λ (nm)
 * @return Bragg wavelength λ_B (nm)
 */
double fbg_bragg_wavelength(double n_eff, double grating_period_nm);

/**
 * Compute the required grating period for a target Bragg wavelength.
 *
 * Λ = λ_B / (2 * n_eff)
 *
 * @param bragg_wl_nm   Target Bragg wavelength (nm)
 * @param n_eff         Effective refractive index
 * @return Required grating period Λ (nm)
 */
double fbg_grating_period(double bragg_wl_nm, double n_eff);

/**
 * Compute the coupling coefficient κ for a uniform FBG.
 *
 * κ = π * Δn_ac / λ_B * η
 *
 * where η ≈ 1 - 1/V² is the mode overlap factor in the core.
 *
 * The coupling coefficient determines the strength of the grating:
 * higher κ → shorter grating for same reflectivity.
 *
 * @param delta_n_ac    AC index modulation amplitude
 * @param bragg_wl_nm   Bragg wavelength (nm)
 * @param v_number      Fiber V-number (2π·a·NA/λ)
 * @return Coupling coefficient κ (1/m)
 */
double fbg_coupling_coefficient(double delta_n_ac, double bragg_wl_nm,
                                 double v_number);

/**
 * Compute the peak reflectivity of a uniform FBG using coupled-mode theory.
 *
 * R_max = tanh²(κ * L)
 *
 * where κ is the coupling coefficient and L is the grating length.
 * This is the exact solution of the coupled-mode equations for a
 * uniform grating at the Bragg wavelength.
 *
 * Derivation: solving dA_f/dz = iκ A_b exp(-i2Δβz) and
 * dA_b/dz = -iκ* A_f exp(i2Δβz) with boundary condition A_b(L)=0.
 *
 * @param kappa          Coupling coefficient (1/m)
 * @param length_m       Grating length (m)
 * @return Peak reflectivity (0..1)
 */
double fbg_peak_reflectivity(double kappa, double length_m);

/**
 * Compute the required grating length for a target peak reflectivity.
 *
 * L = atanh(√R_target) / κ
 *
 * @param target_reflectivity  Target peak reflectivity (0..1)
 * @param kappa                Coupling coefficient (1/m)
 * @return Required grating length (m)
 */
double fbg_required_length(double target_reflectivity, double kappa);

/* =========================================================================
 * FBG Spectral Response (L3, L5)
 * ========================================================================= */

/**
 * Compute the reflection spectrum of a uniform FBG.
 *
 * R(λ) = |κ*sinh(γL) / (Δβ*sinh(γL) + iγ*cosh(γL))|²
 *
 * where:
 *   Δβ = 2π·n_eff·(1/λ - 1/λ_B)  is the detuning parameter
 *   γ  = √(κ² - Δβ²)              is the propagation constant in the grating
 *
 * For |Δβ| < κ (bandgap), γ is real → rapid growth of reflection.
 * For |Δβ| > κ (outside bandgap), γ is imaginary → oscillatory decay.
 *
 * This formula represents the exact coupled-mode solution (Erdogan 1997).
 *
 * @param params          FBG parameters
 * @param wl_nm           Array of wavelengths to evaluate (nm)
 * @param n_wavelengths   Number of wavelength points
 * @param reflectivity    [out] Reflectivity spectrum (0..1)
 * @return WDM_OK on success
 */
int fbg_reflection_spectrum_uniform(const fbg_params_t *params,
                                     const double *wl_nm,
                                     int n_wavelengths,
                                     double *reflectivity);

/**
 * Compute the reflection spectrum of an apodized FBG using transfer matrix method.
 *
 * The grating is divided into M uniform sections. Each section j has:
 *   - Period Λ_j (for chirped gratings)
 *   - Coupling coefficient κ_j (for apodized gratings)
 *
 * The total transfer matrix T = T_M * T_{M-1} * ... * T_1,
 * where T_j is the 2×2 complex matrix for section j.
 *
 * @param params          FBG parameters (including apodization)
 * @param wl_nm           Array of wavelengths (nm)
 * @param n_wavelengths   Number of wavelength points
 * @param num_sections    Number of sections for TMM (higher = more accurate)
 * @param reflectivity    [out] Reflectivity spectrum (0..1)
 * @param group_delay_ps  [out] Group delay spectrum (ps), may be NULL
 * @return WDM_OK on success
 */
int fbg_reflection_spectrum_tmm(const fbg_params_t *params,
                                 const double *wl_nm,
                                 int n_wavelengths,
                                 int num_sections,
                                 double *reflectivity,
                                 double *group_delay_ps);

/**
 * Compute apodization profile value at a given position along the grating.
 *
 * Normalized position z_norm = z/L ∈ [0, 1].
 *
 * Supported apodization functions:
 *   Gaussian:    f(z) = exp(-((z-0.5)/σ)²), σ = Gaussian width
 *   Raised cos:  f(z) = 0.5*(1 + cos(2π(z-0.5)))
 *   Tanh:        f(z) = tanh(β*z)*tanh(β*(1-z)), β controls edge sharpness
 *   Sinc:        f(z) = sinc(a*(z-0.5)), a controls side-lobe width
 *   Blackman:    f(z) = 0.42 - 0.5*cos(2πz) + 0.08*cos(4πz)
 *   Hamming:     f(z) = 0.54 - 0.46*cos(2πz)
 *
 * @param apod_type  Apodization type
 * @param z_norm     Normalized position (0 to 1)
 * @return Apodization amplitude (0 to 1)
 */
double fbg_apodization(fbg_apod_type_t apod_type, double z_norm);

/* =========================================================================
 * FBG Bandwidth Estimation (L3, L5)
 * ========================================================================= */

/**
 * Estimate the 3-dB bandwidth of a uniform FBG.
 *
 * For a strong grating (κL >> 1), the bandwidth in wavelength units is
 * approximately:
 *   Δλ_3dB ≈ λ_B² * κ / (π * n_eff)  [for κL > 3]
 *
 * For a weak grating (κL < 1):
 *   Δλ_3dB ≈ λ_B² / (2 * n_eff * L)  [sinc²-like response]
 *
 * @param params  FBG parameters (must include kappa or delta_n_ac)
 * @param kappa   Coupling coefficient (1/m), or -1 to compute from params
 * @return Estimated 3-dB bandwidth (nm)
 */
double fbg_bandwidth_3db(const fbg_params_t *params, double kappa);

/**
 * Compute the chromatic dispersion of a uniform FBG at the Bragg wavelength.
 *
 * D = d(τ)/dλ ≈ (2*n_eff/c) * (κL)² / (Δλ_3dB * λ_B²)
 *
 * where τ(λ) = -λ²/(2πc) * dφ/dλ is the group delay and
 * D = dτ/dλ is the dispersion parameter.
 *
 * FBGs can provide very high dispersion (1000+ ps/nm) in a compact device,
 * making them ideal for dispersion compensation in WDM systems.
 *
 * @param params          FBG parameters
 * @param kappa           Coupling coefficient (1/m)
 * @return Dispersion at Bragg wavelength (ps/nm)
 */
double fbg_dispersion_at_bragg(const fbg_params_t *params, double kappa);

/* =========================================================================
 * FBG as WDM Add-Drop Filter (L6)
 * ========================================================================= */

/**
 * Determine if a wavelength channel falls within the FBG reflection band.
 *
 * A channel is "dropped" if its center wavelength is within ±BW_3dB/2
 * of the Bragg wavelength.
 *
 * @param channel_wl_nm   Channel center wavelength (nm)
 * @param bragg_wl_nm     FBG Bragg wavelength (nm)
 * @param bandwidth_3db_nm FBG 3-dB reflection bandwidth (nm)
 * @return true if the channel is reflected (dropped)
 */
bool fbg_channel_is_dropped(double channel_wl_nm,
                             double bragg_wl_nm,
                             double bandwidth_3db_nm);

/**
 * Compute crosstalk penalty from FBG side-lobes in a WDM add-drop.
 *
 * Side-lobes of the FBG reflect a small fraction of adjacent channels,
 * causing crosstalk in the drop port and signal loss in the express port.
 *
 * @param params          FBG parameters
 * @param channel_spacing_ghz Channel spacing (GHz)
 * @param adj_reflectivity_db [out] Reflectivity at adjacent channel (dB below peak)
 * @return WDM_OK on success
 */
int fbg_adjacent_channel_isolation(const fbg_params_t *params,
                                    double channel_spacing_ghz,
                                    double *adj_reflectivity_db);

/* =========================================================================
 * Chirped FBG Analysis (L4, L8)
 * ========================================================================= */

/**
 * Compute the reflection bandwidth of a linearly chirped FBG.
 *
 * For a chirped grating with period variation ΔΛ over length L:
 *   Δλ_band = 2 * n_eff * ΔΛ  (total wavelength range)
 *
 * The chirp broadens the reflection bandwidth: instead of reflecting
 * only λ_B, the grating reflects all wavelengths where the local
 * period satisfies the Bragg condition.
 *
 * @param params  FBG parameters with chirp
 * @return Chirped reflection bandwidth (nm)
 */
double fbg_chirped_bandwidth(const fbg_params_t *params);

#ifdef __cplusplus
}
#endif

#endif /* WDM_FBG_H */
