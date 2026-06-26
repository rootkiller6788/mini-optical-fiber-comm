/**
 * @file frequency_recovery.h
 * @brief Frequency offset estimation and compensation for coherent receivers
 *
 * In an intradyne coherent receiver, the LO laser is free-running (not
 * phase-locked to the signal), resulting in a frequency offset Δf between
 * the signal carrier and the LO. This offset appears as a rotating phasor
 * in the baseband signal:
 *
 *   y_k = s_k · exp(j·2π·Δf·kT_s) + n_k
 *
 * where T_s is the symbol period. The frequency offset must be estimated
 * and compensated before carrier phase recovery can operate.
 *
 * Typical LO stability:
 *   - DFB laser: ±2.5 GHz over life (~±1.5 ppm at 193 THz)
 *   - External cavity laser: ±100 MHz
 *   - After temperature control: ±200-500 MHz residual
 *
 * With 32 GBaud symbol rate, Δf·T_s ∈ [-0.0156, +0.0156] for ±500 MHz offset.
 *
 * Reference:
 *   - Leven et al. (2007), "Frequency estimation in intradyne reception"
 *   - Selmi et al. (2009), "Block-wise digital signal processing for
 *     PolMux QAM/PSK optical coherent systems"
 *   - Morelli & Mengali (1998), "Feedforward frequency estimation for
 *     PSK signals"
 */

#ifndef FREQUENCY_RECOVERY_H
#define FREQUENCY_RECOVERY_H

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
 * @brief Frequency offset estimation result
 */
typedef struct {
    double offset_hz;            /**< Estimated frequency offset (Hz) */
    double offset_rad_per_sym;   /**< Offset in rad/symbol: 2π·Δf·T_s */
    double estimation_variance;  /**< Variance of estimate */
    size_t samples_used;         /**< Number of samples for estimation */
    int    valid;                /**< 1 if estimate is reliable */
} freq_estimate_t;

/**
 * @brief Frequency offset compensation state
 *
 * Maintains the compensation phasor that counters the frequency offset.
 * The phasor evolves as:
 *   p_k = exp(-j·2π·Δf_est·kT_s)
 * updated symbol-by-symbol or block-by-block.
 */
typedef struct {
    double         offset_rad_per_sym;  /**< Current offset estimate (rad/sym) */
    complex_double current_phasor;      /**< Current compensation phasor */
    double         residual_offset_rad; /**< Residual offset after compensation */
} freq_compensator_t;

/*----------------------------------------------------------------------------
 * L2: Core Concepts — Estimation Methods
 *----------------------------------------------------------------------------*/

typedef enum {
    FREQ_EST_FFT,            /**< Periodogram / FFT-based estimation */
    FREQ_EST_DIFF_MTH,       /**< Differential M-th power method */
    FREQ_EST_DA_MENGALI,     /**< Data-aided Mengali-Morelli algorithm */
    FREQ_EST_NDA_LR,         /**< Non-data-aided Luise-Reggiannini */
    FREQ_EST_CORRELATOR      /**< Cross-correlation method */
} freq_est_method_t;

/*----------------------------------------------------------------------------
 * L3: Mathematical Structures
 *----------------------------------------------------------------------------*/

/**
 * @brief FFT-based frequency offset estimator
 *
 * The periodogram method estimates the frequency offset by finding the
 * peak in the power spectrum of the M-th power (data-stripped) signal:
 *
 *   P(f) = |FFT{ y_k^M · w_k }|²
 *   Δf̂ = argmax_f P(f) / M
 *
 * The FFT length (N_fft) determines the frequency resolution:
 *   Δf_res = R_s / (M · N_fft)
 * Zero-padding improves accuracy through interpolation.
 */
typedef struct {
    size_t         nfft;           /**< FFT size */
    size_t         zp_factor;      /**< Zero-padding factor */
    int            M;              /**< PSK order for data stripping */
    complex_double *fft_buffer;    /**< FFT working buffer */
    double         *power_spectrum;/**< |FFT|² buffer */
    double         freq_resolution;/**< Frequency resolution (Hz) */
} freq_est_fft_t;

/**
 * @brief Initialize FFT-based frequency estimator
 * @param est       Uninitialized estimator
 * @param nfft      FFT size (power of 2, min 64)
 * @param M         PSK order (4 for QPSK-like)
 * @param symb_rate Symbol rate (Baud)
 * @return 0 on success, -1 on allocation failure
 */
int freq_est_fft_init(freq_est_fft_t *est, size_t nfft, int M,
                      double symb_rate);

/**
 * @brief Estimate frequency offset using FFT method
 * @param est      Initialized estimator
 * @param symbols  Input symbols (after timing recovery)
 * @param n        Number of symbols
 * @return Frequency estimate result
 */
freq_estimate_t freq_est_fft_run(freq_est_fft_t *est,
                                 const complex_double *symbols, size_t n);

/**
 * @brief Free FFT estimator resources
 */
void freq_est_fft_free(freq_est_fft_t *est);

/*----------------------------------------------------------------------------
 * L4: Fundamental Law — Cramér-Rao Bound for Frequency Estimation
 *----------------------------------------------------------------------------*/

/**
 * @brief Modified Cramér-Rao Lower Bound for frequency estimation
 *
 * For a known signal in AWGN:
 *   var(Δf̂·T_s) ≥ 6 / (π² · N · (N²-1) · SNR)
 *
 * For the non-data-aided case with M-PSK data stripping:
 *   var(Δf̂·T_s) ≥ 6 / (π² · M² · N · (N²-1) · SNR_eff)
 *   where SNR_eff = SNR²/(1+2·SNR)
 *
 * @param N        Number of symbols used
 * @param snr      SNR per symbol (linear)
 * @param M        PSK order (1 = known data)
 * @return CRLB variance of (Δf·T_s)
 */
double freq_estimation_crlb(size_t N, double snr, int M);

/*----------------------------------------------------------------------------
 * L5: Algorithms
 *----------------------------------------------------------------------------*/

/**
 * @brief Differential M-th power frequency offset estimation
 *
 * For M-PSK signals, the data modulation is removed by raising to
 * the M-th power. Then the frequency offset is estimated from the
 * phase difference between widely-separated symbols:
 *
 *   R(m) = Σ_{k=m}^{N-1} y_k^M · (y_{k-m}^M)*
 *   Δf̂ = arg{ R(D) } / (2π·M·D·T_s)
 *
 * where D is the differential lag. Larger D gives better accuracy
 * but smaller unambiguous range: |Δf| < R_s/(2·M·D).
 *
 * @param symbols  Input M-PSK symbols
 * @param n        Number of symbols
 * @param M        PSK order
 * @param lag      Differential lag D
 * @param symb_rate Symbol rate (Baud)
 * @return Frequency estimate result
 */
freq_estimate_t freq_estimate_diff_mth(const complex_double *symbols,
                                       size_t n, int M, size_t lag,
                                       double symb_rate);

/**
 * @brief Data-aided frequency offset estimation (Mengali-Morelli)
 *
 * Uses known pilot symbols to obtain a high-accuracy frequency estimate
 * without the SNR penalty of M-th power nonlinearity:
 *
 *   R(m) = Σ_{k=m}^{N-1} s_k*·y_k · s_{k-m}·y_{k-m}*
 *   Δf̂ = Σ_{m=1}^{D} w_m · arg{R(m)·R*(m-1)} / (2π·T_s)
 *
 * where w_m are optimal weighting coefficients given by Mengali & Morelli.
 *
 * @param symbols      Received symbols
 * @param pilot_symbols Known pilot symbols (same length as symbols)
 * @param n            Number of symbols
 * @param symb_rate    Symbol rate (Baud)
 * @return Frequency estimate result
 */
freq_estimate_t freq_estimate_da_mengali(const complex_double *symbols,
                                          const complex_double *pilot_symbols,
                                          size_t n, double symb_rate);

/**
 * @brief Non-data-aided Luise-Reggiannini frequency estimator
 *
 * Based on the autocorrelation of the received signal without
 * explicit data stripping. Suitable for QAM constellations.
 *
 *   R(m) = Σ_{k=m}^{N-1} y_k · y_{k-m}*
 *   Δf̂ = Σ_{m=1}^{D} arg{R(m)} / (2π·T_s·D)
 *
 * @param symbols    Received symbols
 * @param n          Number of symbols
 * @param symb_rate  Symbol rate (Baud)
 * @return Frequency estimate result
 */
freq_estimate_t freq_estimate_lr(const complex_double *symbols,
                                  size_t n, double symb_rate);

/**
 * @brief Initialize frequency compensator
 * @param comp  Uninitialized compensator
 * @param offset_rad_per_sym Initial frequency offset estimate (rad/symbol)
 */
void freq_compensator_init(freq_compensator_t *comp,
                           double offset_rad_per_sym);

/**
 * @brief Apply frequency compensation to one sample
 * @param comp Compensator (phasor advanced automatically)
 * @param x    Input sample
 * @return Frequency-compensated sample
 */
complex_double freq_compensator_apply(freq_compensator_t *comp,
                                       complex_double x);

/**
 * @brief Apply frequency compensation to a block
 * @param comp   Compensator
 * @param x_in   Input samples
 * @param n      Number of samples
 * @param y_out  Compensated output (caller-allocated)
 */
void freq_compensator_apply_block(freq_compensator_t *comp,
                                  const complex_double *x_in, size_t n,
                                  complex_double *y_out);

/**
 * @brief Update frequency offset estimate in compensator
 * @param comp              Compensator to update
 * @param new_offset_rad_per_sym New estimate
 */
void freq_compensator_update(freq_compensator_t *comp,
                             double new_offset_rad_per_sym);

/*----------------------------------------------------------------------------
 * L6: Canonical Problem — Frequency Offset + Phase Recovery
 *----------------------------------------------------------------------------*/

/**
 * @brief Perform combined frequency offset and carrier phase recovery
 *
 * This implements a two-stage recovery:
 *   1. Coarse frequency offset estimation (differential M-th power)
 *   2. Fine carrier phase tracking (Viterbi-Viterbi)
 *
 * The output symbols are fully frequency- and phase-compensated.
 *
 * @param symbols      Received symbols (post-equalization)
 * @param n            Number of symbols
 * @param M            PSK order (4 for QPSK)
 * @param symb_rate    Symbol rate (Baud)
 * @param out          Compensated output symbols (caller-allocated, n)
 * @param freq_offset_out Estimated frequency offset in Hz (output)
 * @return 0 on success, -1 on error
 */
int combined_freq_phase_recovery(const complex_double *symbols,
                                 size_t n, int M, double symb_rate,
                                 complex_double *out,
                                 double *freq_offset_out);

#ifdef __cplusplus
}
#endif

#endif /* FREQUENCY_RECOVERY_H */
