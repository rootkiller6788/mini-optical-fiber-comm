/**
 * @file iq_imbalance.c
 * @brief IQ imbalance modeling, estimation, and compensation
 *
 * Implements the complete IQ imbalance correction pipeline:
 *
 *   1. IQ imbalance model parameters (gain g, phase θ)
 *   2. Image Rejection Ratio (IRR) computation
 *   3. Gram-Schmidt Orthogonalization (GSO) — blind estimation + correction
 *   4. LMS adaptive correction — for time-varying imbalance
 *   5. Direct correction — when imbalance is known from calibration
 *
 * The impairment signal model:
 *   y = α·x + β·x*
 * where:
 *   α = (1 + g·e^{jθ}) / 2
 *   β = (1 - g·e^{-jθ}) / 2
 *
 * This means the desired signal at +f creates an unwanted image at -f
 * with relative amplitude |β/α|.
 *
 * Reference:
 *   Savory, S.J. (2008), Optics Express
 *   Fatadin, I. et al. (2008), IEEE PTL
 *   Roudas, I. et al. (2016), "Coherent Optical Communication Systems"
 */

#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "iq_imbalance.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* =========================================================================
 * L1: IQ Imbalance Model
 * ========================================================================= */

void iq_imbalance_calc_coeffs(iq_imbalance_t *imb)
{
    if (imb == NULL) return;

    double g = imb->gain_imbalance;
    double theta = imb->phase_imbalance_rad;

    /**
     * Compute α and β from gain/phase imbalance:
     *
     *   α = (1 + g·cosθ + j·g·sinθ) / 2
     *   β = (1 - g·cosθ - j·g·sinθ) / 2 (note: conj in formula gives sign change)
     *
     * Derivation:
     *   y = I + j·(g·cosθ·Q + g·sinθ·I)
     *     = I + j·g·cosθ·Q + j·g·sinθ·I
     *
     *   Express x = I + jQ:
     *     I = (x + x*)/2,  jQ = (x - x*)/2
     *
     *   y = (x + x*)/2 + j·g·cosθ·(x - x*)/(2j) + j·g·sinθ·(x + x*)/2
     *     = (x + x*)/2 + g·cosθ·(x - x*)/2 + j·g·sinθ·(x + x*)/2
     *     = x[1/2 + g·cosθ/2 + j·g·sinθ/2] + x*[1/2 - g·cosθ/2 + j·g·sinθ/2]
     *     = α·x + β·x*
     */
    double gc = g * cos(theta);
    double gs = g * sin(theta);

    imb->alpha_real = (1.0 + gc) / 2.0;
    imb->alpha_imag = gs / 2.0;
    imb->beta_real  = (1.0 - gc) / 2.0;
    imb->beta_imag  = gs / 2.0;
}

complex_double iq_imbalance_apply(const iq_imbalance_t *imb,
                                   complex_double x)
{
    if (imb == NULL) return x;

    complex_double alpha = imb->alpha_real + imb->alpha_imag * I;
    complex_double beta  = imb->beta_real  + imb->beta_imag  * I;
    /* y = α·x + β·x* */
    return alpha * x + beta * conj(x);
}

void iq_imbalance_apply_block(const iq_imbalance_t *imb,
                              const complex_double *x_in, size_t n,
                              complex_double *y_out)
{
    if (imb == NULL || x_in == NULL || y_out == NULL) return;

    complex_double alpha = imb->alpha_real + imb->alpha_imag * I;
    complex_double beta  = imb->beta_real  + imb->beta_imag  * I;

    for (size_t i = 0; i < n; i++) {
        y_out[i] = alpha * x_in[i] + beta * conj(x_in[i]);
    }
}

/* =========================================================================
 * L2: Image Rejection Ratio
 * ========================================================================= */

double iq_imbalance_irr(const iq_imbalance_t *imb)
{
    if (imb == NULL) return INFINITY;

    /**
     * Image Rejection Ratio:
     *
     *   IRR = 10·log10(|α|² / |β|²)
     *
     * For small imbalances (g ≈ 1, θ ≪ 1):
     *   |α|² ≈ 1, |β|² ≈ (g-1)²/4 + θ²/4
     *   IRR ≈ -10·log10((Δg)²/4 + θ²/4)
     *        ≈ -10·log10(Δg²/4) for θ≈0
     *
     * Example: g=1.01 (0.087 dB), θ=0 → IRR ≈ 46 dB
     *          g=1.0, θ=3° (0.052 rad) → IRR ≈ 35 dB
     */

    double alpha_mag2 = imb->alpha_real * imb->alpha_real +
                        imb->alpha_imag * imb->alpha_imag;
    double beta_mag2  = imb->beta_real  * imb->beta_real +
                        imb->beta_imag  * imb->beta_imag;

    if (beta_mag2 <= 1e-30) return INFINITY;

    return 10.0 * log10(alpha_mag2 / beta_mag2);
}

/* =========================================================================
 * L3: Gram-Schmidt Orthogonalization (GSO)
 * ========================================================================= */

void gso_corrector_init(gso_corrector_t *gso, double alpha_corr)
{
    if (gso == NULL) return;

    gso->sum_I2 = 0.0;
    gso->sum_Q2 = 0.0;
    gso->sum_IQ = 0.0;
    gso->count = 0;
    gso->alpha_corr = alpha_corr;

    /* Identity correction matrix initially */
    gso->P11 = 1.0; gso->P12 = 0.0;
    gso->P21 = 0.0; gso->P22 = 1.0;

    gso->residual_gain_db = 0.0;
    gso->residual_phase_deg = 0.0;
}

void gso_corrector_accumulate(gso_corrector_t *gso, complex_double x)
{
    if (gso == NULL) return;

    double I_sample = creal(x);
    double Q_sample = cimag(x);

    /**
     * Accumulate second-order statistics:
     *   Σ I², Σ Q², Σ I·Q
     *
     * With forgetting factor α, the statistics track slow variations
     * in the IQ imbalance (e.g., due to temperature changes):
     *   stat_new = α · stat_old + (1-α) · sample
     */

    if (gso->alpha_corr > 0.0 && gso->count > 0) {
        double a = gso->alpha_corr;
        double c = 1.0 - a;
        gso->sum_I2 = a * gso->sum_I2 + c * I_sample * I_sample;
        gso->sum_Q2 = a * gso->sum_Q2 + c * Q_sample * Q_sample;
        gso->sum_IQ = a * gso->sum_IQ + c * I_sample * Q_sample;
    } else {
        gso->sum_I2 += I_sample * I_sample;
        gso->sum_Q2 += Q_sample * Q_sample;
        gso->sum_IQ += I_sample * Q_sample;
    }

    gso->count++;
}

int gso_corrector_estimate(gso_corrector_t *gso)
{
    if (gso == NULL || gso->count < 100) return -1;

    /**
     * Gram-Schmidt Orthogonalization correction matrix computation:
     *
     * From the accumulated statistics, compute the correlation
     * coefficient and gain ratio:
     *
     *   ρ = E{I·Q} / √(E{I²}·E{Q²})   ← correlation coefficient
     *   g = √(E{Q²} / E{I²})           ← gain ratio
     *
     * The correction matrix P is derived from the Cholesky factor
     * of the inverse covariance matrix:
     *
     *   Cov = [[σ_I², σ_IQ], [σ_IQ, σ_Q²]]
     *   P = Chol(Cov^{-1})^T
     *
     * For the 2×2 case:
     *   P11 = 1 / σ_I
     *   P21 = -σ_IQ / (σ_I · σ_I · g_corr)
     *   P22 = 1 / (σ_I · g_corr)
     *
     * More precisely:
     *   P = [[1, 0],
     *        [-ρ/√(1-ρ²), 1/√(1-ρ²)]]
     *      · [[1/σ_I, 0],
     *         [0, 1/σ_Q]]
     */

    double n = (double)gso->count;
    double var_I = gso->sum_I2 / n;
    double var_Q = gso->sum_Q2 / n;
    double cov_IQ = gso->sum_IQ / n;

    if (var_I <= 1e-30) return -1;

    double g_est = sqrt(var_Q / var_I);
    double rho = cov_IQ / sqrt(var_I * var_Q);

    /* Clamp rho to valid range [-1, 1] */
    if (rho > 1.0) rho = 1.0;
    if (rho < -1.0) rho = -1.0;

    double factor = sqrt(1.0 - rho * rho);
    if (factor <= 1e-15) factor = 1e-15; /* Avoid division by zero */

    /* Correction matrix:
     *   P = [[1/σ_I, 0],
     *        [-ρ/(σ_I·√(1-ρ²)), 1/(σ_I·g·√(1-ρ²))]]
     *
     * This maps the impaired [I, Q]^T to the corrected [I', Q']^T:
     *   I' = I / σ_I
     *   Q' = (Q / σ_I - ρ · I / σ_I) / (g · √(1-ρ²))
     */

    double sigma_I = sqrt(var_I);
    gso->P11 = 1.0 / sigma_I;
    gso->P12 = 0.0;
    gso->P21 = -rho / (sigma_I * factor);
    gso->P22 = 1.0 / (sigma_I * g_est * factor);

    /* Estimate residual imbalance */
    double residual_gain = g_est;
    double residual_phase_rad = asin(rho);

    gso->residual_gain_db = 20.0 * log10(residual_gain);
    gso->residual_phase_deg = residual_phase_rad * 180.0 / M_PI;

    return 0;
}

complex_double gso_corrector_apply(const gso_corrector_t *gso,
                                    complex_double x)
{
    if (gso == NULL) return x;

    /**
     * Apply correction:
     *   [I_corr]   [P11  P12]   [I]
     *   [Q_corr] = [P21  P22] · [Q]
     */

    double I_raw = creal(x);
    double Q_raw = cimag(x);

    double I_corr = gso->P11 * I_raw + gso->P12 * Q_raw;
    double Q_corr = gso->P21 * I_raw + gso->P22 * Q_raw;

    return I_corr + Q_corr * I;
}

/* =========================================================================
 * L4: SNR Penalty from IQ Imbalance
 * ========================================================================= */

double iq_imbalance_snr_penalty(double gain_imb, double phase_imb)
{
    /**
     * SNR penalty due to IQ imbalance:
     *
     * The effective signal power is reduced by the image:
     *   SNR_penalty(dB) = 10·log10(1 + |β/α|²)
     *
     * For small imbalances, using Taylor expansion:
     *   |β/α|² ≈ (g-1)²/4 + θ²/4
     *   SNR_penalty ≈ 10·log10(1 + Δg²/4 + θ²/4)
     *               ≈ 4.34·(Δg²/4 + θ²/4) dB   for small x
     */

    /* Compute |β/α|² */
    double gc = gain_imb * cos(phase_imb);
    double gs = gain_imb * sin(phase_imb);

    double alpha_mag2 = (1.0 + gc) * (1.0 + gc) / 4.0 + gs * gs / 4.0;
    double beta_mag2  = (1.0 - gc) * (1.0 - gc) / 4.0 + gs * gs / 4.0;

    if (alpha_mag2 <= 1e-30) return 0.0;

    double penalty = 10.0 * log10(1.0 + beta_mag2 / alpha_mag2);

    return (penalty < 0.0) ? 0.0 : penalty;
}

/* =========================================================================
 * L5: LMS Adaptive IQ Corrector
 * ========================================================================= */

void lms_iq_corrector_init(lms_iq_corrector_t *lms, double mu)
{
    if (lms == NULL) return;

    lms->mu = mu;
    /* Start with identity (no correction) */
    lms->w_I = 1.0;
    lms->w_Q = 1.0;
    lms->w_cross = 0.0;
    lms->iterations = 0;
}

complex_double lms_iq_corrector_adapt(lms_iq_corrector_t *lms,
                                       complex_double x)
{
    if (lms == NULL) return x;

    /**
     * LMS adaptive IQ correction:
     *
     * The corrected output is:
     *   I_out = I_in
     *   Q_out = w_I · Q_in + w_cross · I_in
     *
     * The LMS adaptation enforces:
     *   1. |I_out| = |Q_out| (gain balance)
     *   2. E{I_out · Q_out} = 0 (orthogonality)
     *
     * Cost function:  J = E{(|I_out|² - |Q_out|²)²} + E{(I_out·Q_out)²}
     *
     * Update rules:
     *   w_I ← w_I + μ · (|I|² - |Q_out|²) · Q_out²
     *   w_cross ← w_cross + μ · (I · Q_out) · I
     *
     * Simplified LMS:
     *   w_cross ← w_cross - μ · I_out · Q_out  (decorrelate I, Q)
     *   w_I ← w_I + μ · (|I_out| - |Q_out|)   (balance amplitudes)
     */

    double I_in = creal(x);
    double Q_in = cimag(x);

    /* Apply correction */
    double I_out = I_in;
    double Q_out = lms->w_I * Q_in + lms->w_cross * I_in;

    /* LMS update: decorrelate I and Q */
    double error_cross = -I_out * Q_out;
    lms->w_cross += lms->mu * error_cross;

    /* LMS update: balance amplitudes */
    double error_gain = fabs(I_out) - fabs(Q_out);
    lms->w_I += lms->mu * error_gain;

    lms->iterations++;

    return I_out + Q_out * I;
}

/* =========================================================================
 * L5: Direct IQ Correction (known imbalance)
 * ========================================================================= */

complex_double iq_direct_correct(double gain_imb, double phase_imb,
                                  complex_double x)
{
    /**
     * Direct IQ correction using the inverse impairment matrix.
     *
     * Impairment:  [y_I]   [1       0  ] [I]
     *              [y_Q] = [g·sinθ  g·cosθ] [Q]
     *
     * Correction:  [I]   [1             0     ] [y_I]
     *              [Q] = [-tanθ   (g·cosθ)^{-1}] [y_Q]
     *
     * This requires prior knowledge of g and θ (from calibration).
     */

    double I_in = creal(x);
    double Q_in = cimag(x);

    double cos_th = cos(phase_imb);
    if (fabs(cos_th) < 1e-15) cos_th = 1e-15;

    double I_corr = I_in;
    double Q_corr = (Q_in - gain_imb * sin(phase_imb) * I_in) /
                    (gain_imb * cos_th);

    return I_corr + Q_corr * I;
}

void iq_direct_correct_block(double gain_imb, double phase_imb,
                             const complex_double *x_in, size_t n,
                             complex_double *y_out)
{
    if (x_in == NULL || y_out == NULL) return;
    for (size_t i = 0; i < n; i++) {
        y_out[i] = iq_direct_correct(gain_imb, phase_imb, x_in[i]);
    }
}

/* =========================================================================
 * L6: Blind IQ Imbalance Estimation
 * ========================================================================= */

int estimate_iq_imbalance_blind(const complex_double *samples, size_t n,
                                double *gain_out, double *phase_out)
{
    /**
     * Blind estimation of IQ imbalance using the properness condition.
     *
     * For a proper (circularly symmetric) complex random variable x,
     * the pseudo-covariance is zero:
     *   E{x²} = 0   (real and imag parts uncorrelated and equal variance)
     *
     * For the impaired signal y = α·x + β·x*:
     *   E{y²} = 2αβ·E{|x|²}
     *   E{|y|²} = (|α|² + |β|²)·E{|x|²}
     *
     * From these two equations, we can solve for α and β, and hence g and θ.
     *
     * Approximation for small imbalance:
     *   g ≈ √(E{Q²} / E{I²})
     *   θ ≈ asin(E{I·Q} / √(E{I²}·E{Q²}))
     */

    if (samples == NULL || n < 16) return -1;
    if (gain_out == NULL || phase_out == NULL) return -1;

    double sum_I2 = 0.0, sum_Q2 = 0.0, sum_IQ = 0.0;

    for (size_t i = 0; i < n; i++) {
        double I_val = creal(samples[i]);
        double Q_val = cimag(samples[i]);
        sum_I2 += I_val * I_val;
        sum_Q2 += Q_val * Q_val;
        sum_IQ += I_val * Q_val;
    }

    double N = (double)n;
    double var_I = sum_I2 / N;
    double var_Q = sum_Q2 / N;
    double cov_IQ = sum_IQ / N;

    if (var_I <= 1e-30) return -1;

    /* Gain imbalance: ratio of Q to I standard deviations */
    *gain_out = sqrt(var_Q / var_I);

    /* Phase imbalance: from correlation of I and Q */
    double rho = cov_IQ / sqrt(var_I * var_Q);

    /* Clamp correlation to valid range */
    if (rho > 0.9999) rho = 0.9999;
    if (rho < -0.9999) rho = -0.9999;

    *phase_out = asin(rho);

    return 0;
}
