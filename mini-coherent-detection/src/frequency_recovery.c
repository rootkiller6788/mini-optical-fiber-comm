/**
 * @file frequency_recovery.c
 * @brief Frequency offset estimation and compensation algorithms
 *
 * Implements frequency recovery methods for intradyne coherent receivers:
 *
 *   1. FFT-based (periodogram) estimation — most accurate, higher complexity
 *   2. Differential M-th power — classical method for M-PSK
 *   3. Data-aided Mengali-Morelli — optimal with known pilots
 *   4. Luise-Reggiannini (L&R) — NDA autocorrelation method
 *
 * Frequency offset from LO detuning appears as a rotating phasor:
 *   y_k = s_k · exp(j·2π·Δf·k·T_s) + n_k
 *
 * The offset must be estimated and compensated before carrier phase
 * recovery, as most phase estimators cannot track a frequency offset.
 *
 * Reference:
 *   Leven, A. et al. (2007), IEEE PTL
 *   Selmi, M. et al. (2009), OFC/NFOEC
 *   Mengali, U. & Morelli, M. (1997), IEEE Trans. Comm.
 *   Luise, M. & Reggiannini, R. (1995), IEEE Trans. Comm.
 */

#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "frequency_recovery.h"
#include "phase_estimation.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* =========================================================================
 * L1: Frequency Compensator
 * ========================================================================= */

void freq_compensator_init(freq_compensator_t *comp,
                           double offset_rad_per_sym)
{
    if (comp == NULL) return;

    comp->offset_rad_per_sym = offset_rad_per_sym;
    comp->current_phasor = 1.0 + 0.0 * I;
    comp->residual_offset_rad = 0.0;
}

complex_double freq_compensator_apply(freq_compensator_t *comp,
                                       complex_double x)
{
    if (comp == NULL) return x;

    /**
     * Apply frequency compensation:
     *   y_comp = x · exp(-j·2π·Δf̂·k·T_s)
     *
     * The phasor is updated every sample to track the accumulating
     * phase from the frequency offset.
     */

    complex_double result = x * conj(comp->current_phasor);

    /* Advance phasor: exp(j·ω·T_s) */
    comp->current_phasor *= cexp(I * comp->offset_rad_per_sym);

    return result;
}

void freq_compensator_apply_block(freq_compensator_t *comp,
                                  const complex_double *x_in, size_t n,
                                  complex_double *y_out)
{
    if (comp == NULL || x_in == NULL || y_out == NULL) return;

    for (size_t i = 0; i < n; i++) {
        y_out[i] = freq_compensator_apply(comp, x_in[i]);
    }
}

void freq_compensator_update(freq_compensator_t *comp,
                             double new_offset_rad_per_sym)
{
    if (comp == NULL) return;

    comp->residual_offset_rad = new_offset_rad_per_sym - comp->offset_rad_per_sym;
    comp->offset_rad_per_sym = new_offset_rad_per_sym;
}

/* =========================================================================
 * L3: FFT-based Frequency Estimation
 * ========================================================================= */

/** @brief Simple radix-2 FFT (power-of-2 size) */
static void fft_radix2(complex_double *data, size_t n, int inverse)
{
    if (n < 2) return;

    /* Bit-reversal permutation */
    for (size_t i = 1, j = 0; i < n; i++) {
        size_t bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) {
            complex_double tmp = data[i];
            data[i] = data[j];
            data[j] = tmp;
        }
    }

    /* Cooley-Tukey butterflies */
    for (size_t s = 2; s <= n; s <<= 1) {
        double angle = 2.0 * M_PI / (double)s;
        if (inverse) angle = -angle;
        complex_double w_m = cexp(I * angle);

        for (size_t k = 0; k < n; k += s) {
            complex_double w = 1.0 + 0.0 * I;
            for (size_t j_off = 0; j_off < s / 2; j_off++) {
                complex_double t = w * data[k + j_off + s / 2];
                complex_double u = data[k + j_off];
                data[k + j_off] = u + t;
                data[k + j_off + s / 2] = u - t;
                w *= w_m;
            }
        }
    }

    if (inverse) {
        for (size_t i = 0; i < n; i++) {
            data[i] /= (double)n;
        }
    }
}

int freq_est_fft_init(freq_est_fft_t *est, size_t nfft, int M,
                      double symb_rate)
{
    if (est == NULL || nfft < 64) return -1;

    /* Ensure nfft is power of 2 */
    size_t check = nfft;
    while (check > 1 && (check & 1) == 0) check >>= 1;
    if (check != 1) return -1; /* Not power of 2 */

    est->nfft = nfft;
    est->M = M;
    est->freq_resolution = symb_rate / ((double)M * (double)nfft);

    est->fft_buffer = (complex_double *)calloc(nfft, sizeof(complex_double));
    est->power_spectrum = (double *)calloc(nfft, sizeof(double));

    if (!est->fft_buffer || !est->power_spectrum) {
        freq_est_fft_free(est);
        return -1;
    }

    return 0;
}

void freq_est_fft_free(freq_est_fft_t *est)
{
    if (est == NULL) return;
    free(est->fft_buffer);
    free(est->power_spectrum);
    memset(est, 0, sizeof(*est));
}

freq_estimate_t freq_est_fft_run(freq_est_fft_t *est,
                                 const complex_double *symbols, size_t n)
{
    freq_estimate_t result;
    memset(&result, 0, sizeof(result));

    if (est == NULL || symbols == NULL || n == 0) {
        return result;
    }

    /**
     * FFT-based frequency offset estimation:
     *
     * 1. Strip data modulation by raising to M-th power (for M-PSK)
     * 2. Apply window function (Hann window for sidelobe suppression)
     * 3. Zero-pad to FFT size
     * 4. Compute FFT and find peak in power spectrum
     * 5. Estimate Δf = f_peak / M
     *
     * Resolution: Δf_res = R_s / (M · N_fft)
     */

    size_t effective_n = (n < est->nfft) ? n : est->nfft;

    /* M-th power data stripping + Hann window */
    for (size_t i = 0; i < effective_n; i++) {
        /* Raise to M-th power */
        complex_double y = symbols[i];
        complex_double y_M = 1.0 + 0.0 * I;
        for (int m = 0; m < est->M; m++) y_M *= y;

        /* Hann window: w[i] = 0.5·(1 - cos(2πi/(N-1))) */
        double window = 0.5 * (1.0 - cos(2.0 * M_PI * i / (effective_n - 1)));
        est->fft_buffer[i] = y_M * window;
    }

    /* Zero-pad remaining FFT bins */
    for (size_t i = effective_n; i < est->nfft; i++) {
        est->fft_buffer[i] = 0.0 + 0.0 * I;
    }

    /* Compute FFT */
    fft_radix2(est->fft_buffer, est->nfft, 0);

    /* Compute power spectrum: |FFT|² */
    double max_power = 0.0;
    size_t peak_bin = 0;

    for (size_t i = 0; i < est->nfft; i++) {
        double power = creal(est->fft_buffer[i]) * creal(est->fft_buffer[i]) +
                       cimag(est->fft_buffer[i]) * cimag(est->fft_buffer[i]);
        est->power_spectrum[i] = power;
        if (power > max_power) {
            max_power = power;
            peak_bin = i;
        }
    }

    /* Convert bin index to frequency offset */
    /* FFT bins: 0 to N_fft-1 map to frequencies 0 to R_s */
    /* Positive frequencies: bins 0 to N_fft/2 */
    /* Negative frequencies: bins N_fft/2+1 to N_fft-1 */
    int peak_bin_signed = (int)peak_bin;
    if (peak_bin_signed > (int)(est->nfft / 2)) {
        peak_bin_signed -= (int)est->nfft;
    }

    double offset_hz = (double)peak_bin_signed * est->freq_resolution;

    result.offset_hz = offset_hz;
    result.offset_rad_per_sym = 2.0 * M_PI * offset_hz / (est->freq_resolution *
                                est->nfft * est->M); /* corrected */
    result.samples_used = effective_n;
    result.valid = (max_power > 1e-10) ? 1 : 0;

    return result;
}

/* =========================================================================
 * L4: CRLB for Frequency Estimation
 * ========================================================================= */

double freq_estimation_crlb(size_t N, double snr, int M)
{
    /**
     * Modified Cramér-Rao Lower Bound for frequency offset estimation.
     *
     * For a known signal (data-aided, M=1):
     *   var(Δf̂·T_s) ≥ 6 / (π² · N · (N²-1) · SNR)
     *
     * For NDA with M-PSK (M-th power nonlinearity):
     *   var(Δf̂·T_s) ≥ 6 / (π² · M² · N · (N²-1) · SNR_eff)
     *   where SNR_eff = SNR² / (1 + 2·SNR)
     *
     * This bound shows that estimation accuracy improves as:
     *   - O(1/N³) with the number of symbols
     *   - O(1/SNR) with signal quality
     *   - O(1/M²) penalty for NDA vs DA
     */
    if (N < 2 || snr <= 0.0) return INFINITY;

    double N_dbl = (double)N;
    double m2 = (double)(M * M);

    /* Effective SNR after M-th power nonlinearity */
    double snr_eff;
    if (M == 1) {
        snr_eff = snr; /* Data-aided */
    } else {
        snr_eff = snr * snr / (1.0 + 2.0 * snr);
    }

    if (snr_eff <= 0.0) return INFINITY;

    return 6.0 / (M_PI * M_PI * m2 * N_dbl * (N_dbl * N_dbl - 1.0) * snr_eff);
}

/* =========================================================================
 * L5: Differential M-th Power Estimator
 * ========================================================================= */

freq_estimate_t freq_estimate_diff_mth(const complex_double *symbols,
                                       size_t n, int M, size_t lag,
                                       double symb_rate)
{
    freq_estimate_t result;
    memset(&result, 0, sizeof(result));

    if (symbols == NULL || n < lag + 8 || lag == 0) return result;

    /**
     * Differential M-th power frequency estimator:
     *
     *   1. Raise to M-th power: z_k = y_k^M
     *   2. Compute correlation at lag D: R(D) = Σ z_k · z_{k-D}*
     *   3. Estimate: Δf̂ = arg{R(D)} / (2π·M·D·T_s)
     *
     * Unambiguous range: |Δf| < R_s / (2·M·D)
     *
     * Estimation variance (high SNR):
     *   var(Δf̂·T_s) ≈ 1 / (2π² · M² · D² · N · SNR)
     *
     * Larger D → better accuracy but smaller unambiguous range.
     * Typical choice: D ≈ N/8 for balanced accuracy/range.
     */

    /* Compute R(D) = Σ z_k · z_{k-D}* */
    complex_double sum_R = 0.0 + 0.0 * I;

    for (size_t k = lag; k < n; k++) {
        /* z_k = y_k^M */
        complex_double z_k = 1.0 + 0.0 * I;
        complex_double yk = symbols[k];
        for (int m = 0; m < M; m++) z_k *= yk;

        /* z_{k-D}^* */
        complex_double z_kmd = 1.0 + 0.0 * I;
        complex_double ykmd = symbols[k - lag];
        for (int m = 0; m < M; m++) z_kmd *= ykmd;

        sum_R += z_k * conj(z_kmd);
    }

    /* Estimate frequency offset */
    double phase = carg(sum_R);
    double offset_rad_per_sym = phase / ((double)M * (double)lag);

    result.offset_rad_per_sym = offset_rad_per_sym;
    result.offset_hz = offset_rad_per_sym * symb_rate / (2.0 * M_PI);
    result.samples_used = n - lag;
    result.valid = 1;

    return result;
}

/* =========================================================================
 * L5: Data-Aided Mengali-Morelli Estimator
 * ========================================================================= */

freq_estimate_t freq_estimate_da_mengali(const complex_double *symbols,
                                          const complex_double *pilot_symbols,
                                          size_t n, double symb_rate)
{
    freq_estimate_t result;
    memset(&result, 0, sizeof(result));

    if (symbols == NULL || pilot_symbols == NULL || n < 8) return result;

    /**
     * Data-Aided frequency estimation (Mengali-Morelli algorithm):
     *
     * Given known pilot symbols s_k:
     *   1. Remove data modulation: z_k = y_k · s_k*
     *   2. Compute autocorrelation: R(m) = Σ_{k=m}^{N-1} z_k · z_{k-m}*
     *   3. Weighted combination:
     *      Δf̂ = (1/(2π·T_s)) · Σ_{m=1}^{D} w_m · arg{R(m)·R*(m-1)}
     *
     * The optimal weights w_m are:
     *   w_m = 3·(N-m)·(N-m+1) - D·(D+1)
     *        ───────────────────────────────
     *         D·(4D² - 6D·N + 3N² - 1)
     *
     * For simplicity, we use equal weights w_m = 1/D.
     */

    /* Step 1: Remove modulation */
    complex_double *z = (complex_double *)calloc(n, sizeof(complex_double));
    if (z == NULL) return result;

    for (size_t k = 0; k < n; k++) {
        z[k] = symbols[k] * conj(pilot_symbols[k]);
    }

    /* Step 2: Compute correlations R(1), R(2), ... R(D) */
    size_t D = n / 4; /* Use up to N/4 lags */
    if (D < 4) D = 4;
    if (D > n - 2) D = n - 2;

    complex_double *R = (complex_double *)calloc(D + 1, sizeof(complex_double));
    if (R == NULL) { free(z); return result; }

    for (size_t m = 1; m <= D; m++) {
        complex_double sum = 0.0 + 0.0 * I;
        for (size_t k = m; k < n; k++) {
            sum += z[k] * conj(z[k - m]);
        }
        R[m] = sum;
    }

    /* Step 3: Weighted phase difference combination */
    double phase_sum = 0.0;
    for (size_t m = 1; m < D; m++) {
        complex_double diff_prod = R[m + 1] * conj(R[m]);
        double phase_diff = carg(diff_prod);
        phase_sum += phase_diff;
    }

    double avg_phase_diff = phase_sum / (double)(D - 1);
    double offset_rad_per_sym = avg_phase_diff / (2.0 * M_PI);

    result.offset_rad_per_sym = offset_rad_per_sym;
    result.offset_hz = offset_rad_per_sym * symb_rate;
    result.samples_used = n;
    result.valid = 1;

    free(z);
    free(R);
    return result;
}

/* =========================================================================
 * L5: Luise-Reggiannini (L&R) Estimator
 * ========================================================================= */

freq_estimate_t freq_estimate_lr(const complex_double *symbols,
                                  size_t n, double symb_rate)
{
    freq_estimate_t result;
    memset(&result, 0, sizeof(result));

    if (symbols == NULL || n < 8) return result;

    /**
     * Luise-Reggiannini frequency estimator:
     *
     * Non-data-aided estimator based on autocorrelation:
     *
     *   R(m) = (1/(N-m)) · Σ_{k=m}^{N-1} y_k · y_{k-m}*
     *   Δf̂ = (1/(π·D·(D+1)·T_s)) · Σ_{m=1}^{D} arg{R(m)}
     *
     * This works for arbitrary QAM constellations because the
     * autocorrelation preserves frequency information while
     * averaging out the random modulation.
     *
     * Optimal D ≈ N/2 for best accuracy.
     */

    size_t D = n / 2;
    if (D < 4) D = 4;
    if (D > n - 1) D = n - 1;

    double phase_sum = 0.0;

    for (size_t m = 1; m <= D; m++) {
        complex_double sum = 0.0 + 0.0 * I;
        for (size_t k = m; k < n; k++) {
            sum += symbols[k] * conj(symbols[k - m]);
        }
        phase_sum += carg(sum);
    }

    double offset_rad_per_sym = phase_sum /
                                (M_PI * (double)D * (double)(D + 1));

    result.offset_rad_per_sym = offset_rad_per_sym;
    result.offset_hz = offset_rad_per_sym * symb_rate / (2.0 * M_PI);
    result.samples_used = n;
    result.valid = 1;

    return result;
}

/* =========================================================================
 * L6: Combined Frequency + Phase Recovery
 * ========================================================================= */

int combined_freq_phase_recovery(const complex_double *symbols,
                                 size_t n, int M, double symb_rate,
                                 complex_double *out,
                                 double *freq_offset_out)
{
    if (symbols == NULL || out == NULL) return -1;
    if (n < 32) return -1;

    /**
     * Two-stage recovery:
     *
     * Stage 1: Coarse frequency offset estimation
     *   Use differential M-th power with lag = n/8.
     *
     * Stage 2: Fine carrier phase tracking
     *   After coarse frequency compensation, apply Viterbi-Viterbi
     *   phase estimation on the entire residual signal.
     *
     * This combined approach handles both the large initial frequency
     * uncertainty (coarse stage) and the residual phase noise (fine stage).
     */

    size_t lag = n / 8;
    if (lag < 4) lag = 4;

    /* Stage 1: Coarse frequency estimate */
    freq_estimate_t freq_est = freq_estimate_diff_mth(symbols, n, M, lag,
                                                       symb_rate);
    double offset_rad = freq_est.offset_rad_per_sym;

    if (freq_offset_out != NULL) *freq_offset_out = freq_est.offset_hz;

    /* Frequency compensation */
    freq_compensator_t comp;
    freq_compensator_init(&comp, offset_rad);

    complex_double *freq_comp = (complex_double *)calloc(n, sizeof(complex_double));
    if (freq_comp == NULL) return -1;

    freq_compensator_apply_block(&comp, symbols, n, freq_comp);

    /* Stage 2: Viterbi-Viterbi phase estimation */
    vv_estimator_t vv_est;
    size_t window = n / 4;
    if (window < 16) window = 16;
    if (vv_estimator_init(&vv_est, M, window) != 0) {
        free(freq_comp);
        return -1;
    }

    /* Run VV over all frequency-compensated symbols to get phase */
    for (size_t i = 0; i < n; i++) {
        double phase = vv_estimator_update(&vv_est, freq_comp[i]);
        /* Apply phase compensation */
        out[i] = freq_comp[i] * cexp(-I * phase);
    }

    vv_estimator_free(&vv_est);
    free(freq_comp);

    return 0;
}
