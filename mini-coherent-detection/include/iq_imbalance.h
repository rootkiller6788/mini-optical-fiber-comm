/**
 * @file iq_imbalance.h
 * @brief IQ imbalance modeling and compensation for coherent receivers
 *
 * In a coherent optical receiver using a 90° optical hybrid, the in-phase
 * (I) and quadrature (Q) components should be perfectly orthogonal with
 * equal amplitude. In practice, imperfections in the hybrid, photodiodes,
 * and ADCs cause:
 *   - Gain imbalance: g ≠ 1  (amplitude mismatch between I and Q paths)
 *   - Phase imbalance: θ ≠ 90° (quadrature phase error)
 *
 * The impaired signal model:
 *   y_I = I + n_I
 *   y_Q = g · (Q·cos(θ) + I·sin(θ)) + n_Q
 *
 * Equivalently expressed as a 2×2 real matrix operating on [I, Q]^T:
 *   [y_I]   [ 1     0   ] [I]
 *   [y_Q] = [g·sinθ g·cosθ] [Q]
 *
 * Reference:
 *   - Savory, S.J. (2008), "Digital filters for coherent optical receivers"
 *   - Fatadin et al. (2008), "Compensation of quadrature imbalance in an
 *     optical QPSK coherent receiver"
 *   - Roudas et al. (2016), "Coherent optical communication systems"
 */

#ifndef IQ_IMBALANCE_H
#define IQ_IMBALANCE_H

#include <stddef.h>
#include <complex.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef double complex complex_double;

/*----------------------------------------------------------------------------
 * L1: Core Definitions
 *----------------------------------------------------------------------------*/

/**
 * @brief IQ imbalance parameters
 *
 * Describes the gain and phase mismatch between I and Q channels.
 *
 * Gain imbalance g (linear): ratio of Q-channel amplitude to I-channel.
 *   g_dB = 20·log10(g)
 *   Typical values: g ∈ [0.9, 1.1] (≈ ±0.9 dB)
 *
 * Phase imbalance θ (radians): deviation from 90° orthogonality.
 *   θ_dB = measured as I/Q phase error
 *   Typical values: θ ∈ [-10°, +10°] = [-0.17, +0.17] rad
 *
 * The combined complex signal becomes:
 *   y = I + j·(g·cosθ·Q + g·sinθ·I)
 *     = α·(I + j·Q) + β·(I - j·Q)
 *   where α = (1 + g·e^{jθ})/2, β = (1 - g·e^{-jθ})/2
 */
typedef struct {
    double gain_imbalance;       /**< Gain ratio g = A_Q / A_I (linear) */
    double phase_imbalance_rad;  /**< Phase error θ (radians) */
    double alpha_real;           /**< α coefficient (real part) */
    double alpha_imag;           /**< α coefficient (imag part) */
    double beta_real;            /**< β coefficient (real part) */
    double beta_imag;            /**< β coefficient (imag part) */
} iq_imbalance_t;

/**
 * @brief Compute α and β coefficients from gain/phase imbalance
 *
 * α = (1 + g·exp(jθ)) / 2
 * β = (1 - g·exp(-jθ)) / 2
 *
 * The impaired signal:  y_impaired = α·x + β·x*
 *
 * @param imb Imbalance struct to update (alpha/beta fields filled)
 */
void iq_imbalance_calc_coeffs(iq_imbalance_t *imb);

/**
 * @brief Apply IQ imbalance to a clean signal
 * @param imb     Imbalance parameters
 * @param x       Clean complex signal
 * @return Impaired signal y = α·x + β·x*
 */
complex_double iq_imbalance_apply(const iq_imbalance_t *imb,
                                   complex_double x);

/**
 * @brief Apply IQ imbalance to a block of samples
 * @param imb      Imbalance parameters
 * @param x_in     Clean input samples
 * @param n        Number of samples
 * @param y_out    Impaired output samples (caller-allocated, n elements)
 */
void iq_imbalance_apply_block(const iq_imbalance_t *imb,
                              const complex_double *x_in, size_t n,
                              complex_double *y_out);

/*----------------------------------------------------------------------------
 * L2: Core Concepts — Image Rejection Ratio
 *----------------------------------------------------------------------------*/

/**
 * @brief Image Rejection Ratio (IRR)
 *
 * In the presence of IQ imbalance, the desired signal at frequency +f
 * creates an image at frequency -f with amplitude proportional to β.
 *
 *   IRR (dB) = 10·log10(|α|² / |β|²)
 *
 * A perfect system has IRR → ∞ (no image). Practical systems typically
 * require IRR > 30 dB for QPSK, > 40 dB for 16-QAM.
 *
 * @param imb IQ imbalance parameters
 * @return IRR in dB
 */
double iq_imbalance_irr(const iq_imbalance_t *imb);

/*----------------------------------------------------------------------------
 * L3: Mathematical Structures — Correction Matrices
 *----------------------------------------------------------------------------*/

/**
 * @brief Gram-Schmidt Orthogonalization (GSO) state
 *
 * GSO corrects IQ imbalance by estimating and inverting the
 * 2×2 impairment matrix. The method works by:
 *
 *   1. Estimating correlation between I and Q components
 *   2. Computing the Cholesky factor of the inverse correlation matrix
 *   3. Applying the correction as a linear transformation
 *
 * This is the most widely used IQ imbalance compensation algorithm
 * in commercial coherent receivers because it is:
 *   - Blind (no training data required)
 *   - Computationally efficient (2×2 matrix multiply per sample)
 *   - Asymptotically optimal under Gaussian signal statistics
 */
typedef struct {
    /* Accumulated statistics */
    double sum_I2;               /**< Σ I_k² */
    double sum_Q2;               /**< Σ Q_k² */
    double sum_IQ;               /**< Σ I_k·Q_k */
    size_t count;                /**< Number of samples accumulated */
    double alpha_corr;           /**< Forgetting factor for tracking (0-1) */

    /* Computed correction matrix */
    double P11, P12, P21, P22;   /**< 2×2 correction matrix */

    /* Output statistics for validation */
    double residual_gain_db;     /**< Residual gain imbalance after correction */
    double residual_phase_deg;   /**< Residual phase error after correction */
} gso_corrector_t;

/**
 * @brief Initialize GSO corrector
 * @param gso             Uninitialized corrector
 * @param alpha_corr      Forgetting factor (0=no forgetting, ~0.99 for tracking)
 */
void gso_corrector_init(gso_corrector_t *gso, double alpha_corr);

/**
 * @brief Estimate IQ imbalance correction matrix from accumulated statistics
 *
 * Computes the correction matrix P from accumulated moments.
 * P = [[1, 0], [-ρ/√(1-ρ²), 1/√(1-ρ²)·1/g]]
 * where ρ = correlation(I,Q) and g² = var(Q)/var(I)
 *
 * @param gso GSO corrector (correction matrix updated in-place)
 * @return 0 on success, -1 if insufficient data
 */
int gso_corrector_estimate(gso_corrector_t *gso);

/**
 * @brief Apply GSO correction to one sample
 * @param gso GSO corrector with estimated correction matrix
 * @param x   Impaired sample
 * @return Corrected sample
 */
complex_double gso_corrector_apply(const gso_corrector_t *gso,
                                    complex_double x);

/**
 * @brief Accumulate statistics from a sample
 * @param gso GSO corrector (statistics updated in-place)
 * @param x   Impaired sample
 */
void gso_corrector_accumulate(gso_corrector_t *gso, complex_double x);

/*----------------------------------------------------------------------------
 * L4: Fundamental Law — SNR Penalty from IQ Imbalance
 *----------------------------------------------------------------------------*/

/**
 * @brief SNR penalty due to IQ imbalance
 *
 * For a given IQ imbalance, the effective SNR is degraded by:
 *   SNR_penalty(dB) = 10·log10( (|α|² + |β|²) / |α|² )
 *                    = 10·log10( 1 + |β/α|² )
 *
 * For small imbalances, this simplifies to:
 *   SNR_penalty(dB) ≈ 4.34·[ (g-1)²/4 + (θ)²/4 ]
 *
 * @param gain_imb   Gain imbalance (linear ratio g)
 * @param phase_imb  Phase imbalance (radians)
 * @return SNR penalty in dB
 */
double iq_imbalance_snr_penalty(double gain_imb, double phase_imb);

/*----------------------------------------------------------------------------
 * L5: Algorithms — Advanced Correction Methods
 *----------------------------------------------------------------------------*/

/**
 * @brief Adaptive IQ imbalance correction using LMS
 *
 * Uses the Least Mean Squares algorithm to adaptively estimate and
 * correct IQ imbalance without explicit statistics computation.
 *
 * The cost function:  J = E{ |Im{y_corr}|² } + E{ (|y_corr|² - 1)² }
 * which enforces:     E{Im{y_corr}·Re{y_corr}} = 0  (orthogonality)
 *                     E{|y_corr|²} = 1              (properness)
 *
 * This is suited for tracking time-varying imbalances in deployed systems.
 */
typedef struct {
    double mu;                   /**< LMS step size */
    double w_I;                  /**< I-channel weight (converges to correction) */
    double w_Q;                  /**< Q-channel weight */
    double w_cross;              /**< Cross-coupling weight */
    size_t iterations;           /**< Number of iterations applied */
} lms_iq_corrector_t;

/**
 * @brief Initialize LMS IQ corrector
 * @param lms  Uninitialized corrector
 * @param mu   LMS step size (0 < mu < 2/λ_max, typical ~0.001-0.01)
 */
void lms_iq_corrector_init(lms_iq_corrector_t *lms, double mu);

/**
 * @brief Adapt LMS IQ corrector with one sample
 * @param lms  LMS corrector (updated in-place)
 * @param x    Impaired sample
 * @return Corrected sample after adaptation
 */
complex_double lms_iq_corrector_adapt(lms_iq_corrector_t *lms,
                                       complex_double x);

/**
 * @brief Frequency-independent IQ correction (direct inverse)
 *
 * Given known (or estimated) g and θ, directly compute the inverse
 * impairment matrix and apply it:
 *
 * [I_corr]   [ 1         0     ]^{-1} [y_I]
 * [Q_corr] = [ g·sinθ   g·cosθ ]      [y_Q]
 *
 * This is the simplest approach when the imbalance parameters are
 * already known from calibration.
 *
 * @param gain_imb   Gain imbalance g
 * @param phase_imb  Phase imbalance θ (rad)
 * @param x          Impaired sample
 * @return Corrected sample
 */
complex_double iq_direct_correct(double gain_imb, double phase_imb,
                                  complex_double x);

/**
 * @brief Correct a block of samples with direct inverse
 * @param gain_imb   Gain imbalance g
 * @param phase_imb  Phase imbalance θ (rad)
 * @param x_in       Impaired input samples
 * @param n          Number of samples
 * @param y_out      Corrected output samples
 */
void iq_direct_correct_block(double gain_imb, double phase_imb,
                             const complex_double *x_in, size_t n,
                             complex_double *y_out);

/*----------------------------------------------------------------------------
 * L6: Canonical Problem — End-to-End IQ Correction Pipeline
 *----------------------------------------------------------------------------*/

/**
 * @brief Estimate IQ imbalance from received data (blind estimation)
 *
 * Uses the circularity assumption of communications signals:
 *   E{x²} = 0  for a proper complex random variable
 * From this:
 *   E{y²} = 2αβ · E{|s|²}  →  estimate αβ from sample second moment
 *   E{|y|²} = (|α|² + |β|²) · E{|s|²}
 *
 * @param samples  Impaired samples
 * @param n        Number of samples
 * @param gain_out Estimated gain imbalance (output)
 * @param phase_out Estimated phase imbalance in radians (output)
 * @return 0 on success, -1 on insufficient data
 */
int estimate_iq_imbalance_blind(const complex_double *samples, size_t n,
                                double *gain_out, double *phase_out);

#ifdef __cplusplus
}
#endif

#endif /* IQ_IMBALANCE_H */
