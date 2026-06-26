/**
 * @file phase_estimation.c
 * @brief Carrier phase estimation algorithms implementation
 *
 * Implements the key phase estimation algorithms used in coherent
 * optical receivers:
 *
 *   1. Viterbi-Viterbi (M-th power) — optimal for M-PSK at low SNR
 *   2. Blind Phase Search (BPS) — universal for QAM formats
 *   3. Decision-Directed PLL — low-complexity tracking
 *   4. Data-Aided Maximum Likelihood — pilot-tone based
 *
 * Phase noise is modeled as a Wiener process with variance σ² = 2π·Δν·T_s
 * where Δν is the combined transmit + LO laser linewidth.
 *
 * Reference:
 *   Viterbi, A.J. & Viterbi, A.M. (1983), IEEE Trans. Inf. Theory
 *   Pfau, T. et al. (2009), J. Lightwave Technol., vol. 27, no. 8
 *   Savory, S.J. (2008), Optics Express, vol. 16, no. 2
 */

#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>
#include "phase_estimation.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifndef M_SQRT2
#define M_SQRT2 1.41421356237309504880
#endif

/* =========================================================================
 * L1: Phase Noise Process
 * ========================================================================= */

/** @brief Simple LCG PRNG for Gaussian generation */
static unsigned int lcg_step(unsigned int *seed)
{
    *seed = 1664525u * (*seed) + 1013904223u;
    return *seed;
}

/** @brief Box-Muller: uniform [0,1) from LCG */
static double lcg_uniform(unsigned int *seed)
{
    return (double)lcg_step(seed) / 4294967296.0;
}

/** @brief Box-Muller: standard normal N(0,1) */
static double box_muller(unsigned int *seed)
{
    double u1 = lcg_uniform(seed);
    if (u1 < 1e-15) u1 = 1e-15;
    double u2 = lcg_uniform(seed);
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
}

void phase_noise_init(phase_noise_process_t *proc,
                      double linewidth, double symb_rate,
                      unsigned int seed)
{
    if (proc == NULL) return;
    proc->total_linewidth_hz = linewidth;
    proc->ts = 1.0 / symb_rate;
    /* σ² = 2π·Δν·T_s */
    proc->sigma2 = 2.0 * M_PI * linewidth * proc->ts;
    proc->current_phase = 0.0;
    proc->seed = seed;
}

double phase_noise_step(phase_noise_process_t *proc)
{
    if (proc == NULL) return 0.0;

    /* Wiener process: φ_{k+1} = φ_k + w_k, w_k ~ N(0, σ²) */
    double increment = sqrt(proc->sigma2) * box_muller(&proc->seed);
    proc->current_phase += increment;
    return proc->current_phase;
}

void phase_noise_generate(phase_noise_process_t *proc, size_t n, double *out)
{
    if (proc == NULL || out == NULL) return;
    for (size_t i = 0; i < n; i++) {
        out[i] = phase_noise_step(proc);
    }
}

/* =========================================================================
 * L4: CRLB and Performance Bounds
 * ========================================================================= */

double phase_estimation_crlb(size_t N, double snr)
{
    /**
     * Cramér-Rao Lower Bound for carrier phase estimation
     * with known data in AWGN:
     *
     *   var(φ̂) ≥ 1 / (2 · N · SNR)
     *
     * This is the absolute minimum variance achievable by any
     * unbiased estimator. The DA-ML estimator achieves this bound
     * asymptotically in N.
     */
    if (N == 0) return INFINITY;
    if (snr <= 0.0) return INFINITY;
    return 1.0 / (2.0 * (double)N * snr);
}

double vv_phase_variance(int M, size_t N, double snr, double linewidth_ts)
{
    /**
     * Approximate V&V phase error variance:
     *
     *   var(φ̂) ≈ 1 / (2N · SNR_eff) + (π · Δν·T_s · N) / 3
     *
     * where SNR_eff = SNR² / (M·(1 + 2·SNR)) accounts for the
     * noise enhancement from the M-th power operation.
     *
     * The first term is the AWGN contribution (post-M-th-power SNR loss),
     * the second term is the phase noise penalty from the averaging window.
     */
    if (N == 0) return INFINITY;

    /* SNR after M-th power nonlinearity */
    double snr_eff = snr * snr / (M * (1.0 + 2.0 * snr));
    if (snr_eff <= 0.0) snr_eff = snr / (M * M); /* low-SNR approximation */

    double awgn_term = 1.0 / (2.0 * (double)N * snr_eff);
    double phase_term = M_PI * linewidth_ts * (double)N / 3.0;

    return awgn_term + phase_term;
}

double bps_linewidth_tolerance(size_t block_length)
{
    /**
     * Maximum tolerable linewidth-symbol-period product for BPS.
     *
     * Based on the condition that the phase change over the block length
     * must be much less than the minimum angular separation between
     * constellation points:
     *
     *   Δν·T_s_max ≈ 1 / (2π · N_BPS)
     *
     * For QPSK (M=4), the angular separation between test phases is
     * π/2. Typically B=32 test phases gives angular resolution of
     * π/(2·32) ≈ 2.8°, sufficient to resolve Δν·T_s up to ~5e-3.
     */
    if (block_length == 0) return 0.0;
    return 1.0 / (2.0 * M_PI * (double)block_length);
}

/* =========================================================================
 * L5: Viterbi-Viterbi Estimator
 * ========================================================================= */

int vv_estimator_init(vv_estimator_t *est, int M, size_t window)
{
    if (est == NULL || window == 0) return -1;
    if (M != 2 && M != 4 && M != 8) return -1; /* Only M-PSK */

    est->M = M;
    est->window_length = window;
    est->window_buffer = (complex_double *)calloc(window, sizeof(complex_double));
    if (est->window_buffer == NULL) return -1;

    est->window_sum = 0.0 + 0.0 * I;
    est->write_idx = 0;
    est->count = 0;
    est->previous_estimate = 0.0;

    return 0;
}

void vv_estimator_free(vv_estimator_t *est)
{
    if (est == NULL) return;
    free(est->window_buffer);
    memset(est, 0, sizeof(*est));
}

double vv_estimator_update(vv_estimator_t *est, complex_double symbol)
{
    if (est == NULL) return 0.0;

    /**
     * Viterbi-Viterbi algorithm (simplified sliding window):
     *
     * For each incoming symbol y_k:
     *   1. Raise to M-th power: z_k = y_k^M
     *      This removes the M-PSK data modulation:
     *      For QPSK (M=4): (exp(j·π/2·m))^4 = exp(j·2π·m) = 1
     *   2. Maintain running sum over window: S_k = Σ_{i=0}^{N-1} z_{k-i}
     *   3. Phase estimate: φ̂_k = (1/M) · arg(S_k)
     */

    /* Compute y^M */
    complex_double y_pow_M = 1.0 + 0.0 * I;
    complex_double y = symbol;
    for (int m = 0; m < est->M; m++) {
        y_pow_M *= y;
    }

    /* Sliding window update */
    size_t idx = est->write_idx % est->window_length;

    if (est->count >= est->window_length) {
        /* Subtract oldest sample */
        est->window_sum -= est->window_buffer[idx];
    }

    est->window_buffer[idx] = y_pow_M;
    est->window_sum += y_pow_M;
    est->write_idx = (est->write_idx + 1) % est->window_length;

    if (est->count < est->window_length) {
        est->count++;
    }

    /* Extract phase */
    double raw_phase = carg(est->window_sum) / (double)est->M;

    return raw_phase;
}

/* =========================================================================
 * L5: Blind Phase Search (BPS)
 * ========================================================================= */

int bps_estimator_init(bps_estimator_t *est, int M, size_t block_length,
                       int B, const complex_double *constellation)
{
    if (est == NULL || constellation == NULL) return -1;
    if (B < 4 || block_length < 2) return -1;

    est->B = B;
    est->M = M;
    est->block_length = block_length;
    est->previous_estimate = 0.0;

    /* Allocate test phase array */
    est->test_phases = (double *)calloc(B, sizeof(double));
    if (est->test_phases == NULL) return -1;

    /* Uniformly spaced test phases in [0, 2π/M) */
    double phase_step = 2.0 * M_PI / ((double)M * (double)B);
    for (int b = 0; b < B; b++) {
        est->test_phases[b] = (double)b * phase_step;
    }

    /* Copy constellation */
    est->constellation = (complex_double *)calloc(M, sizeof(complex_double));
    if (est->constellation == NULL) {
        free(est->test_phases);
        return -1;
    }
    memcpy(est->constellation, constellation, M * sizeof(complex_double));

    return 0;
}

void bps_estimator_free(bps_estimator_t *est)
{
    if (est == NULL) return;
    free(est->test_phases);
    free(est->constellation);
    memset(est, 0, sizeof(*est));
}

double bps_estimate_block(bps_estimator_t *est,
                          const complex_double *symbols, size_t n)
{
    /**
     * Blind Phase Search algorithm:
     *
     *   For each test phase φ_b:
     *     1. Rotate all symbols: ỹ_k = y_k · exp(-j·φ_b)
     *     2. Decide nearest constellation point: d̂_k = dec(ỹ_k)
     *     3. Compute squared distance: Σ |ỹ_k - d̂_k|²
     *   Select: φ̂ = argmin_{φ_b} Σ |ỹ_k - d̂_k|²
     *
     * This is a feedforward estimator suitable for arbitrary QAM
     * formats. With B test phases and block length N, complexity
     * is O(B·N·M) per block.
     */

    if (est == NULL || symbols == NULL || n == 0) return 0.0;

    size_t effective_n = (n < est->block_length) ? n : est->block_length;
    double best_phase = 0.0;
    double best_metric = INFINITY;

    for (int b = 0; b < est->B; b++) {
        double phi = est->test_phases[b];
        double metric = 0.0;

        for (size_t k = 0; k < effective_n; k++) {
            /* Rotate symbol by -φ_b */
            complex_double rotated = symbols[k] * cexp(-I * phi);

            /* Find nearest constellation point */
            double min_dist = INFINITY;
            for (int m = 0; m < est->M; m++) {
                complex_double diff = rotated - est->constellation[m];
                double dist = creal(diff) * creal(diff) +
                              cimag(diff) * cimag(diff);
                if (dist < min_dist) min_dist = dist;
            }
            metric += min_dist;
        }

        if (metric < best_metric) {
            best_metric = metric;
            best_phase = phi;
        }
    }

    /* Phase unwrapping relative to previous estimate */
    double unwrapped = phase_unwrap(best_phase, est->previous_estimate, est->M);
    est->previous_estimate = unwrapped;

    return unwrapped;
}

/* =========================================================================
 * L5: Decision-Directed PLL
 * ========================================================================= */

void dd_pll_init(dd_pll_t *pll, double damping, double loop_bw)
{
    if (pll == NULL) return;

    /**
     * PI loop filter coefficients for 2nd-order PLL:
     *
     * Given damping factor ζ and normalized loop bandwidth B_L·T_s:
     *   θ_n = B_L·T_s / (ζ + 1/(4ζ))
     *   K_p = 4ζ·θ_n / (1 + 2ζ·θ_n + θ_n²)
     *   K_i = 4θ_n² / (1 + 2ζ·θ_n + θ_n²)
     *
     * For ζ = 1/√2 ≈ 0.707 (critically damped):
     *   θ_n = B_L·T_s / (0.707 + 0.3535) ≈ B_L·T_s / 1.061
     */
    double theta_n = loop_bw / (damping + 1.0 / (4.0 * damping));
    double denom = 1.0 + 2.0 * damping * theta_n + theta_n * theta_n;

    pll->Kp = 4.0 * damping * theta_n / denom;
    pll->Ki = 4.0 * theta_n * theta_n / denom;
    pll->phase_estimate = 0.0;
    pll->integrator = 0.0;
    pll->freq_estimate = 0.0;
    pll->previous_symbol = 0.0 + 0.0 * I;
}

/**
 * @brief Simple hard decision for QPSK (used by DD-PLL)
 */
static int hard_decision_qpsk(complex_double y, complex_double *decided)
{
    if (decided == NULL) return -1;

    double yi = creal(y);
    double yq = cimag(y);

    int idx;
    if (yi >= 0.0 && yq >= 0.0) idx = 0;
    else if (yi < 0.0 && yq >= 0.0) idx = 1;
    else if (yi < 0.0 && yq < 0.0) idx = 2;
    else idx = 3;

    /* QPSK points normalized to unit power: {±1±j}/√2 */
    switch (idx) {
        case 0: *decided = ( 1.0 + 1.0 * I) / M_SQRT2; break;
        case 1: *decided = (-1.0 + 1.0 * I) / M_SQRT2; break;
        case 2: *decided = (-1.0 - 1.0 * I) / M_SQRT2; break;
        case 3: *decided = ( 1.0 - 1.0 * I) / M_SQRT2; break;
        default: return -1;
    }
    return 0;
}

/**
 * @brief Hard decision for 16-QAM
 */
static int hard_decision_16qam(complex_double y, complex_double *decided)
{
    if (decided == NULL) return -1;

    double d = 2.0 / sqrt(10.0);
    double yi = creal(y);
    double yq = cimag(y);

    /* Quantize to nearest {±d, ±3d} */
    double I_dec;
    if (yi > 2.0 * d) I_dec = 3.0 * d;
    else if (yi > 0.0) I_dec = d;
    else if (yi > -2.0 * d) I_dec = -d;
    else I_dec = -3.0 * d;

    double Q_dec;
    if (yq > 2.0 * d) Q_dec = 3.0 * d;
    else if (yq > 0.0) Q_dec = d;
    else if (yq > -2.0 * d) Q_dec = -d;
    else Q_dec = -3.0 * d;

    *decided = I_dec + Q_dec * I;
    return 0;
}

double dd_pll_update(dd_pll_t *pll, complex_double received,
                     complex_double *decided, const complex_double *pilot_known,
                     int M)
{
    if (pll == NULL) return 0.0;

    /**
     * DD-PLL phase error detection:
     *
     *   e_k = Im{ y_k · conj(d̂_k) }
     *
     * For small phase errors, this approximates sin(φ - φ̂) ≈ φ - φ̂.
     * The PI loop filter then drives the residual error to zero.
     *
     * The Costas loop equivalent for QPSK uses:
     *   e_k = sgn(Re{y})·Im{y} - sgn(Im{y})·Re{y}
     */

    complex_double d_hat;

    if (pilot_known != NULL) {
        d_hat = *pilot_known;
    } else if (M == 4) {
        hard_decision_qpsk(received, &d_hat);
    } else if (M == 16) {
        hard_decision_16qam(received, &d_hat);
    } else {
        /* For other formats, use nearest QPSK subset */
        hard_decision_qpsk(received, &d_hat);
    }

    /* Phase error: Im{y · conj(d̂)} */
    complex_double err_complex = received * conj(d_hat);
    double phase_error = cimag(err_complex);

    /* PI loop filter update */
    double Kp = pll->Kp;
    double Ki = pll->Ki;

    pll->integrator += Ki * phase_error;
    double correction = Kp * phase_error + pll->integrator;

    pll->phase_estimate += correction;
    pll->freq_estimate = correction; /* Approximate frequency */

    /* Store current symbol */
    pll->previous_symbol = received;

    if (decided != NULL) *decided = d_hat;

    return pll->phase_estimate;
}

/* =========================================================================
 * L5: Data-Aided ML Estimator
 * ========================================================================= */

int da_ml_estimator_init(da_ml_estimator_t *est,
                         const complex_double *pilot_symbols,
                         size_t pilot_len)
{
    if (est == NULL || pilot_symbols == NULL || pilot_len == 0) return -1;

    est->pilot_symbols = (complex_double *)calloc(pilot_len,
                                                   sizeof(complex_double));
    if (est->pilot_symbols == NULL) return -1;

    memcpy(est->pilot_symbols, pilot_symbols,
           pilot_len * sizeof(complex_double));
    est->pilot_length = pilot_len;

    return 0;
}

void da_ml_estimator_free(da_ml_estimator_t *est)
{
    if (est == NULL) return;
    free(est->pilot_symbols);
    memset(est, 0, sizeof(*est));
}

double da_ml_estimate_phase(da_ml_estimator_t *est,
                            const complex_double *received)
{
    /**
     * Maximum Likelihood phase estimate (data-aided):
     *
     *   φ̂ = arg{ Σ_{k=0}^{N-1} s_k* · y_k }
     *
     * where s_k are the known pilot symbols and y_k are the received
     * symbols. This is the matched-filter solution for phase estimation
     * in AWGN—it correlates the received signal with the known data
     * and extracts the phase.
     *
     * The variance of this estimator achieves the CRLB:
     *   var(φ̂) = 1/(2·N·SNR)
     */
    if (est == NULL || received == NULL) return 0.0;

    complex_double sum = 0.0 + 0.0 * I;

    for (size_t k = 0; k < est->pilot_length; k++) {
        /* Correlate received with conjugate of pilot */
        sum += conj(est->pilot_symbols[k]) * received[k];
    }

    return carg(sum);
}

/* =========================================================================
 * Utility Functions
 * ========================================================================= */

double phase_unwrap(double phase_new, double phase_prev, int M)
{
    /**
     * Phase unwrapping for M-fold ambiguity:
     *
     * The phase estimate from V&V or BPS is inherently ambiguous
     * modulo 2π/M due to the symmetry of the M-PSK or QAM
     * constellation. Unwrapping removes cycle slips by assuming
     * the phase varies slowly relative to the symbol rate.
     *
     * If |phase_new - phase_prev| > π/M, a cycle slip is detected
     * and corrected by adding/subtracting 2π/M.
     */

    double ambiguity = 2.0 * M_PI / (double)M;
    double delta = phase_new - phase_prev;

    /* Wrap delta into [-π/M, π/M] */
    while (delta > ambiguity / 2.0) {
        delta -= ambiguity;
        phase_new -= ambiguity;
    }
    while (delta < -ambiguity / 2.0) {
        delta += ambiguity;
        phase_new += ambiguity;
    }

    return phase_new;
}

int mqam_decide_symbol(complex_double symbol, int M,
                       const complex_double *constellation)
{
    if (constellation == NULL) return -1;

    double best_dist = INFINITY;
    int best_idx = 0;

    for (int m = 0; m < M; m++) {
        complex_double diff = symbol - constellation[m];
        double dist = creal(diff) * creal(diff) +
                      cimag(diff) * cimag(diff);
        if (dist < best_dist) {
            best_dist = dist;
            best_idx = m;
        }
    }

    return best_idx;
}

void generate_qam_constellation(int M, complex_double *out)
{
    if (out == NULL) return;

    /**
     * Generate normalized M-QAM constellation with Gray coding.
     *
     * Normalization ensures E[|s|²] = 1, which sets the reference
     * power for SNR calculations.
     */

    /* Scale factor for E[|s|²] = 1 */
    /* For M-QAM: avg power = 2(M-1)/3 · d² → d = √(3/(2(M-1))) */
    /* For M=4 (QPSK): normalized points are {±1±j}/√2, d = 1/√2 */
    double d = (M <= 4) ? (1.0 / M_SQRT2) : sqrt(3.0 / (2.0 * (M - 1.0)));

    if (M == 4) {
        /* QPSK: {±1±j}/√2 → avg power = 1 */
        out[0] = ( 1.0 + 1.0 * I) * d;
        out[1] = (-1.0 + 1.0 * I) * d;
        out[2] = (-1.0 - 1.0 * I) * d;
        out[3] = ( 1.0 - 1.0 * I) * d;
    } else {
        /* Square M-QAM: M = 16, 64, 256 */
        int side = (int)sqrt((double)M);
        for (int m = 0; m < M; m++) {
            int i_idx = m % side;
            int q_idx = m / side;
            double I_val = (2.0 * i_idx - side + 1.0) * d;
            double Q_val = (2.0 * q_idx - side + 1.0) * d;
            out[m] = I_val + Q_val * I;
        }
    }
}
