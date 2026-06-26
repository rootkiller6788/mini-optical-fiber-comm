/**
 * @file polarization_tracking.h
 * @brief Polarization demultiplexing and tracking for coherent receivers
 *
 * In standard single-mode fiber (SSMF), the optical signal propagates in
 * two degenerate polarization modes. Random birefringence along the fiber
 * causes polarization rotation, and polarization mode dispersion (PMD)
 * causes differential group delay between the two principal states of
 * polarization. A coherent receiver must adaptively separate (demultiplex)
 * the two polarization channels and track the time-varying channel.
 *
 * The polarization-multiplexed system model:
 *   [x_out]   [h_xx  h_xy]   [x_in]
 *   [y_out] = [h_yx  h_yy] · [y_in]  +  noise
 *
 * where h(t) is the 2×2 Jones channel matrix that varies slowly compared
 * to the symbol rate (~kHz for aerial fiber, ~Hz for buried fiber).
 *
 * Reference:
 *   - Savory, S.J. (2008), "Digital filters for coherent optical receivers,"
 *     Optics Express, vol. 16, no. 2.
 *   - Kikuchi, K. (2011), "Performance analyses of polarization demultiplexing
 *     based on constant-modulus algorithm in digital coherent optical receivers"
 *   - Godard, D. (1980), "Self-recovering equalization and carrier tracking
 *     in two-dimensional data communication systems"
 *   - Johnson, R. et al. (1998), "Blind equalization using the constant
 *     modulus criterion: A review"
 */

#ifndef POLARIZATION_TRACKING_H
#define POLARIZATION_TRACKING_H

#include <stddef.h>
#include <stdint.h>
#include <complex.h>
#include "coherent_detection.h"

#ifdef __cplusplus
extern "C" {
#endif

/*----------------------------------------------------------------------------
 * L1: Core Definitions — Polarization & PMD
 *----------------------------------------------------------------------------*/

/**
 * @brief Polarization rotation on the Poincaré sphere
 *
 * Any lossless polarization transformation can be represented as
 * a rotation of the Stokes vector on the Poincaré sphere.
 * The rotation axis and angle characterize the birefringence.
 */
typedef struct {
    double axis_s1;    /**< Rotation axis S1 component (normalized) */
    double axis_s2;    /**< Rotation axis S2 component (normalized) */
    double axis_s3;    /**< Rotation axis S3 component (normalized) */
    double angle_rad;  /**< Rotation angle (radians) */
} poincare_rotation_t;

/**
 * @brief Polarization Mode Dispersion (PMD) parameters
 *
 * PMD is characterized by the differential group delay (DGD) Δτ
 * between the fast and slow principal states of polarization (PSP).
 *
 * First-order PMD:  DGD = Δτ (ps)
 *   Mean DGD:  E{Δτ} = D_pmd · √L
 *   where D_pmd is the PMD coefficient (ps/√km) and L is fiber length.
 *
 * Second-order PMD: frequency dependence of DGD and PSP
 */
typedef struct {
    double dgd_ps;               /**< Instantaneous DGD (picoseconds) */
    double mean_dgd_ps;          /**< Mean DGD over wavelength (ps) */
    double pmd_coeff_ps_per_rtkm;/**< PMD coefficient (ps/√km) */
    double fiber_length_km;      /**< Fiber length (km) */
    double psps_fast_s1;         /**< Fast PSP S1 (Stokes space) */
    double psps_fast_s2;         /**< Fast PSP S2 */
    double psps_fast_s3;         /**< Fast PSP S3 */
    double sopmd_dgd_per_ps;     /**< 2nd-order: d(DGD)/dω (ps²) */
} pmd_params_t;

/**
 * @brief 2×2 MIMO equalizer tap structure for polarization demux
 *
 * The adaptive equalizer uses four FIR filters arranged in a butterfly
 * (MIMO) structure to undo the channel mixing:
 *
 *   x_eq[k] = Σ_i hxx[i]·x_in[k-i] + Σ_i hxy[i]·y_in[k-i]
 *   y_eq[k] = Σ_i hyx[i]·x_in[k-i] + Σ_i hyy[i]·y_in[k-i]
 *
 * The taps are adapted using the Constant Modulus Algorithm (CMA).
 */
typedef struct {
    size_t         ntaps;         /**< Number of taps per FIR filter */
    complex_double *hxx;          /**< h_xx taps */
    complex_double *hxy;          /**< h_xy taps */
    complex_double *hyx;          /**< h_yx taps */
    complex_double *hyy;          /**< h_yy taps */
    /* Delay lines (circular buffers) */
    complex_double *x_delay;      /**< X-input delay line */
    complex_double *y_delay;      /**< Y-input delay line */
    size_t         delay_write;   /**< Current write position in delay lines */
    /* CMA parameters */
    double         mu;            /**< CMA step size */
    double         target_modulus;/**< R = E{|s|⁴}/E{|s|²} */
    size_t         iteration;     /**< CMA iteration counter */
} mimo_equalizer_t;

/*----------------------------------------------------------------------------
 * L2: Core Concepts — State of Polarization Tracking
 *----------------------------------------------------------------------------*/

typedef struct {
    double last_s1, last_s2, last_s3;  /**< Last Stokes vector */
    double velocity_sop_rad_per_sec;   /**< SOP rotation speed */
    size_t samples_since_update;       /**< Samples since last SOP update */
} sop_tracker_t;

/**
 * @brief Initialize SOP tracker
 */
void sop_tracker_init(sop_tracker_t *tracker);

/**
 * @brief Update SOP tracker with new Stokes measurement
 * @param tracker Tracker state (updated in-place)
 * @param s1, s2, s3 Stokes vector components (normalized)
 * @param dt       Time step (seconds)
 */
void sop_tracker_update(sop_tracker_t *tracker, double s1, double s2, double s3,
                        double dt);

/*----------------------------------------------------------------------------
 * L3: Mathematical Structures — Jones & Stokes Calculus
 *----------------------------------------------------------------------------*/

/**
 * @brief Poincaré rotation to Jones matrix
 *
 * Converts a rotation on the Poincaré sphere (axis n̂, angle θ)
 * to the equivalent 2×2 Jones matrix:
 *   J = cos(θ/2)·I - j·sin(θ/2)·(n̂·σ⃗)
 * where σ⃗ are the Pauli spin matrices.
 *
 * @param rot Rotation parameters
 * @param J_out Output Jones matrix
 */
void poincare_to_jones(const poincare_rotation_t *rot,
                       jones_matrix_t *J_out);

/**
 * @brief PMD emulation: split signal into PSPs with DGD
 *
 * Projects the input field onto the fast and slow PSPs and applies
 * the differential delay:
 *   E_out(t) = E_fast(t)·ê_fast + E_slow(t - Δτ)·ê_slow
 *
 * @param pmd    PMD parameters
 * @param x_in   Input X-polarization sample
 * @param y_in   Input Y-polarization sample
 * @param x_out  Output X-pol (caller-allocated)
 * @param y_out  Output Y-pol (caller-allocated)
 * @param dt     Sampling interval (seconds)
 */
void pmd_apply(const pmd_params_t *pmd,
               double x_in[], double y_in[], size_t n,
               double x_out[], double y_out[], double dt);

/*----------------------------------------------------------------------------
 * L4: Fundamental Laws — PMD outage probability
 *----------------------------------------------------------------------------*/

/**
 * @brief PMD outage probability (Maxwellian DGD distribution)
 *
 * The instantaneous DGD follows a Maxwellian distribution:
 *   f(Δτ) = (32/π²) · (Δτ²/⟨Δτ⟩³) · exp(-4Δτ²/π⟨Δτ⟩²)
 *
 * Outage occurs when DGD exceeds a threshold, causing the receiver
 * to lose tracking. The first-order outage probability:
 *   P_out = P(Δτ > Δτ_max) = exp(-4·Δτ_max² / (π·⟨Δτ⟩²))
 *
 * @param mean_dgd_ps  Mean DGD (ps)
 * @param threshold_ps DGD threshold for outage (ps)
 * @return Outage probability
 */
double pmd_outage_probability(double mean_dgd_ps, double threshold_ps);

/*----------------------------------------------------------------------------
 * L5: Algorithms — CMA Equalizer
 *----------------------------------------------------------------------------*/

/**
 * @brief Initialize MIMO CMA equalizer
 * @param eq     Uninitialized equalizer struct
 * @param ntaps  Number of taps per filter (odd, center-tap init)
 * @param mu     CMA step size (typical 1e-4 to 1e-3)
 * @param M      Modulation order (determines target modulus)
 * @return 0 on success, -1 on allocation failure
 */
int mimo_equalizer_init(mimo_equalizer_t *eq, size_t ntaps,
                        double mu, int M);

/**
 * @brief Free MIMO equalizer resources
 */
void mimo_equalizer_free(mimo_equalizer_t *eq);

/**
 * @brief Process one dual-pol sample through the CMA equalizer
 *
 * CMA cost function for each polarization:
 *   J = E{ (|x_eq|² - R)² } + E{ (|y_eq|² - R)² }
 *
 * The tap update rule uses stochastic gradient descent:
 *   hxx[k] ← hxx[k] - μ·(|x_eq|²-R)·x_eq·conj(x_in[k])
 *   hxy[k] ← hxy[k] - μ·(|x_eq|²-R)·x_eq·conj(y_in[k])
 *   hyx[k] ← hyx[k] - μ·(|y_eq|²-R)·y_eq·conj(x_in[k])
 *   hyy[k] ← hyy[k] - μ·(|y_eq|²-R)·y_eq·conj(y_in[k])
 *
 * @param eq    Initialized equalizer (taps updated in-place)
 * @param x_in  Input X-pol sample
 * @param y_in  Input Y-pol sample
 * @param x_out Equalized X output (set by this function)
 * @param y_out Equalized Y output (set by this function)
 */
void mimo_equalizer_process(mimo_equalizer_t *eq,
                            complex_double x_in, complex_double y_in,
                            complex_double *x_out, complex_double *y_out);

/**
 * @brief Process a block of dual-pol samples
 * @param eq     Initialized equalizer
 * @param x_in   X-pol input array
 * @param y_in   Y-pol input array
 * @param n      Number of samples
 * @param x_out  X-pol equalized output (caller-allocated, n)
 * @param y_out  Y-pol equalized output (caller-allocated, n)
 */
void mimo_equalizer_process_block(mimo_equalizer_t *eq,
                                  const complex_double *x_in,
                                  const complex_double *y_in,
                                  size_t n,
                                  complex_double *x_out,
                                  complex_double *y_out);

/**
 * @brief Compute equalizer SNR (mean squared error to constellation)
 * @param eq       Initialized equalizer
 * @param x_eq     Equalized X-pol samples
 * @param y_eq     Equalized Y-pol samples
 * @param n        Number of samples
 * @param constel  Constellation points
 * @param M        Constellation order
 * @return MSE (linear), -1 on error
 */
double mimo_equalizer_mse(const mimo_equalizer_t *eq,
                          const complex_double *x_eq,
                          const complex_double *y_eq,
                          size_t n,
                          const complex_double *constel, int M);

/*----------------------------------------------------------------------------
 * L6: Canonical Problem — End-to-End Polarization Demux
 *----------------------------------------------------------------------------*/

/**
 * @brief Blind polarization demultiplexing using CMA
 *
 * This is the canonical problem: given dual-polarization samples with
 * unknown polarization rotation, adaptively separate them using only
 * the constant modulus property of the transmitted signal.
 *
 * Convergence typically requires several thousand symbols and depends on:
 *   - Step size μ: smaller → slower but more stable
 *   - Number of taps: more taps → handles higher PMD but slower convergence
 *   - Initialization: center-tap = 1+0j for hxx,hyy; 0+0j for hxy,hyx
 *
 * @param x_raw       Raw X-pol samples (after CD comp, timing recovery)
 * @param y_raw       Raw Y-pol samples
 * @param n           Number of samples
 * @param M           Modulation order (4 for QPSK, 16 for 16-QAM)
 * @param ntaps       Number of CMA taps
 * @param x_demux     Demultiplexed X output (caller-allocated, n)
 * @param y_demux     Demultiplexed Y output (caller-allocated, n)
 * @param converged   Output: 1 if CMA converged, 0 otherwise
 * @return 0 on success, -1 on error
 */
int polarization_demux_blind(const complex_double *x_raw,
                             const complex_double *y_raw,
                             size_t n, int M, size_t ntaps,
                             complex_double *x_demux,
                             complex_double *y_demux,
                             int *converged);

#ifdef __cplusplus
}
#endif

#endif /* POLARIZATION_TRACKING_H */
