/**
 * @file phase_estimation.h
 * @brief Carrier phase estimation algorithms for coherent optical receivers
 *
 * Phase noise from semiconductor lasers is the dominant impairment in
 * coherent systems using higher-order modulation formats. The combined
 * linewidth of transmitter and LO lasers introduces a time-varying
 * phase rotation that must be tracked and compensated.
 *
 * Reference:
 *   - Viterbi & Viterbi (1983), "Nonlinear estimation of PSK-modulated
 *     carrier phase with application to burst digital transmission"
 *   - Pfau et al. (2009), "Hardware-Efficient Coherent Digital Receiver
 *     Concept With Feedforward Carrier Recovery for M-QAM Constellations"
 *   - Savory, S.J. (2008), "Digital filters for coherent optical receivers"
 *
 * Key concepts:
 *   - Phase noise is a Wiener process: φ_k = φ_{k-1} + w_k
 *     where w_k ~ N(0, σ²) with σ² = 2π·Δν·T_s
 *   - For M-PSK, raising to M-th power removes data modulation
 *   - For QAM, partitioning into QPSK-like subsets enables phase recovery
 *   - Feedforward (non-data-aided) vs feedback (decision-directed) approaches
 */

#ifndef PHASE_ESTIMATION_H
#define PHASE_ESTIMATION_H

#include <stddef.h>
#include <stdint.h>
#include <complex.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef double complex complex_double;

/*----------------------------------------------------------------------------
 * L1: Core Definitions — Phase Noise Models
 *----------------------------------------------------------------------------*/

/**
 * @brief Laser phase noise process state
 *
 * Models the phase evolution as a discrete-time Wiener process,
 * which produces a Lorentzian optical spectrum with FWHM = Δν.
 */
typedef struct {
    double total_linewidth_hz;  /**< Combined Tx + LO linewidth (Hz) */
    double ts;                  /**< Symbol period (seconds) */
    double sigma2;              /**< Step variance: 2π·Δν·T_s */
    double current_phase;       /**< Current phase value (radians) */
    unsigned int seed;          /**< PRNG seed for reproducibility */
} phase_noise_process_t;

/**
 * @brief Initialize a phase noise process
 * @param proc       Uninitialized struct pointer
 * @param linewidth  Combined linewidth (Hz)
 * @param symb_rate  Symbol rate (Baud)
 * @param seed       PRNG seed
 */
void phase_noise_init(phase_noise_process_t *proc,
                      double linewidth, double symb_rate,
                      unsigned int seed);

/**
 * @brief Advance phase noise process by one step
 * @param proc Initialized process state
 * @return New phase value (radians)
 */
double phase_noise_step(phase_noise_process_t *proc);

/**
 * @brief Generate N samples of phase noise
 * @param proc  Initialized process state
 * @param n     Number of samples
 * @param out   Output array (caller-allocated, n elements)
 */
void phase_noise_generate(phase_noise_process_t *proc, size_t n, double *out);

/*----------------------------------------------------------------------------
 * L2: Core Concepts — Phase Estimation Methods
 *----------------------------------------------------------------------------*/

typedef enum {
    PHASE_EST_VV,        /**< Viterbi-Viterbi (M-th power) */
    PHASE_EST_BPS,       /**< Blind Phase Search */
    PHASE_EST_DD_PLL,    /**< Decision-Directed PLL */
    PHASE_EST_DA_ML      /**< Data-Aided Maximum Likelihood */
} phase_est_method_t;

/**
 * @brief Phase estimator configuration
 */
typedef struct {
    phase_est_method_t method;
    int    modulation_order;      /**< M-QAM order (4, 16, 64) */
    size_t block_length;          /**< Block size for BPS */
    int    bps_test_phases;       /**< Number of test phases for BPS (typ. 32-64) */
    double pll_damping;           /**< DD-PLL damping factor ζ */
    double pll_loop_bw;           /**< DD-PLL loop bandwidth (normalized to Rs) */
    double pll_phase_margin;      /**< DD-PLL phase margin estimate (rad) */
    int    unwrap_enabled;        /**< Enable phase unwrapping */
} phase_estimator_config_t;

/*----------------------------------------------------------------------------
 * L3: Mathematical Structures
 *----------------------------------------------------------------------------*/

/**
 * @brief Viterbi-Viterbi phase estimator state
 *
 * For M-PSK, the VV estimator works by:
 *   1. Raising each symbol to the M-th power → removes modulation
 *   2. Summing over a window of N symbols → averages noise
 *   3. Taking 1/M of the argument → phase estimate
 *   4. M-fold phase ambiguity resolved by differential coding or pilot symbols
 *
 *   φ̂ = (1/M) · arg{ Σ_{k=1}^{N} y_k^M }
 *   where y_k are received symbols
 */
typedef struct {
    int            M;                  /**< PSK order (4 for QPSK) */
    size_t         window_length;      /**< Averaging window length */
    complex_double window_sum;         /**< Running sum of y_k^M */
    complex_double *window_buffer;     /**< Circular buffer for sliding window */
    size_t         write_idx;          /**< Current write position */
    size_t         count;              /**< Number of samples accumulated */
    double         previous_estimate;  /**< For unwrapping continuity */
} vv_estimator_t;

/**
 * @brief Blind Phase Search (BPS) estimator state
 *
 * BPS tests a set of discrete phase rotations and selects the one
 * minimizing the squared distance to the nearest constellation point:
 *
 *   φ̂_k = argmin_φ Σ_{n} |y_{k-n}·e^{-jφ} - dec(y_{k-n}·e^{-jφ})|²
 *
 * BPS is widely used in commercial coherent receivers because it handles
 * arbitrary QAM formats and has good linewidth tolerance.
 */
typedef struct {
    int            B;                  /**< Number of test phases */
    int            M;                  /**< Modulation order */
    size_t         block_length;       /**< Block averaging length */
    double        *test_phases;        /**< Array of B test phases [0, 2π/M) */
    double         previous_estimate;  /**< Previous best phase (rad) */
    complex_double *constellation;     /**< Normalized constellation points */
} bps_estimator_t;

/**
 * @brief Decision-Directed PLL state
 *
 * The DD-PLL operates on a symbol-by-symbol basis:
 *   e_k = Im{ y_k · conj(d̂_k) }     ← phase error (Costas-like)
 *   φ_{k+1} = φ_k + K_p·e_k + K_i·Σ e_j    ← PI loop filter
 * where d̂_k is the decided symbol.
 */
typedef struct {
    double         Kp;                 /**< Proportional gain */
    double         Ki;                 /**< Integral gain */
    double         phase_estimate;     /**< Current phase (rad) */
    double         integrator;         /**< PI integrator state */
    double         freq_estimate;      /**< Frequency offset estimate (rad/symbol) */
    complex_double previous_symbol;    /**< Previous received symbol */
} dd_pll_t;

/**
 * @brief Maximum Likelihood (Data-Aided) phase estimator
 *
 * Uses known pilot symbols to derive the ML phase estimate:
 *   φ̂ = arg{ Σ s_k* · y_k }
 * where s_k are known transmitted symbols.
 * This is the Cramér-Rao efficient estimator for AWGN with known data.
 */
typedef struct {
    complex_double *pilot_symbols;     /**< Known pilot sequence */
    size_t          pilot_length;      /**< Pilot sequence length */
} da_ml_estimator_t;

/*----------------------------------------------------------------------------
 * L4: Fundamental Laws — Phase Estimation Performance
 *----------------------------------------------------------------------------*/

/**
 * @brief Cramér-Rao Lower Bound for carrier phase estimation
 *
 * For a known signal in AWGN, the CRLB for phase estimation is:
 *   var(φ̂) ≥ 1 / (2·N·SNR)
 * where N is the number of symbols used and SNR is per-symbol.
 *
 * @param N        Number of symbols used in estimation
 * @param snr      SNR per symbol (linear)
 * @return CRLB variance (rad²)
 */
double phase_estimation_crlb(size_t N, double snr);

/**
 * @brief Phase error variance for Viterbi-Viterbi estimator
 *
 * Approximate variance for M-PSK V&V estimator:
 *   var(φ̂) ≈ 1/(2N·SNR) + (π·Δν·T_s·N)/3
 * The first term is AWGN contribution, the second is phase noise penalty.
 *
 * @param M              PSK order
 * @param N              Averaging window length
 * @param snr            SNR per symbol (linear)
 * @param linewidth_ts   Δν·T_s product
 * @return Phase error variance (rad²)
 */
double vv_phase_variance(int M, size_t N, double snr, double linewidth_ts);

/**
 * @brief Linewidth tolerance for BPS
 *
 * The maximum tolerable linewidth-symbol-period product for BPS:
 *   Δν·T_s_max ≈ 1 / (2π·N_BPS)
 * where N_BPS is the block averaging length.
 * Beyond this, cycle slips become frequent.
 *
 * @param block_length  BPS block averaging length
 * @return Maximum Δν·T_s product
 */
double bps_linewidth_tolerance(size_t block_length);

/*----------------------------------------------------------------------------
 * L5: Phase Estimation Algorithm Implementations
 *----------------------------------------------------------------------------*/

/**
 * @brief Initialize Viterbi-Viterbi estimator
 * @param est      Uninitialized estimator
 * @param M        PSK order (4 for QPSK)
 * @param window   Averaging window length
 * @return 0 on success, -1 on allocation failure
 */
int vv_estimator_init(vv_estimator_t *est, int M, size_t window);

/**
 * @brief Free Viterbi-Viterbi estimator resources
 */
void vv_estimator_free(vv_estimator_t *est);

/**
 * @brief Process one symbol through V&V estimator
 * @param est    Initialized estimator
 * @param symbol Received complex symbol
 * @return Phase estimate (radians, [0, 2π/M) without unwrapping)
 */
double vv_estimator_update(vv_estimator_t *est, complex_double symbol);

/**
 * @brief Initialize BPS estimator
 * @param est           Uninitialized estimator
 * @param M             Modulation order
 * @param block_length  Block averaging length
 * @param B             Number of test phases (typical 32-64)
 * @param constellation Normalized constellation points (M elements)
 * @return 0 on success, -1 on error
 */
int bps_estimator_init(bps_estimator_t *est, int M, size_t block_length,
                       int B, const complex_double *constellation);

/**
 * @brief Free BPS estimator resources
 */
void bps_estimator_free(bps_estimator_t *est);

/**
 * @brief Estimate phase for a block of symbols using BPS
 * @param est      Initialized estimator
 * @param symbols  Input block of symbols
 * @param n        Number of symbols
 * @return Best phase estimate (radians)
 */
double bps_estimate_block(bps_estimator_t *est,
                          const complex_double *symbols, size_t n);

/**
 * @brief Initialize Decision-Directed PLL
 * @param pll    Uninitialized PLL
 * @param dampling   Damping factor ζ (typ. 0.707)
 * @param loop_bw    Normalized loop bandwidth B_L·T_s
 */
void dd_pll_init(dd_pll_t *pll, double damping, double loop_bw);

/**
 * @brief Update DD-PLL with one received symbol
 * @param pll          Initialized PLL (updated in-place)
 * @param received     Received complex symbol
 * @param decided      Decided constellation point (use NULL for pilot-based)
 * @param pilot_known  Known pilot symbol (NULL for decision-directed)
 * @param M            Modulation order (for decision, if pilot_known is NULL)
 * @return Current phase estimate (radians)
 */
double dd_pll_update(dd_pll_t *pll, complex_double received,
                     complex_double *decided, const complex_double *pilot_known,
                     int M);

/**
 * @brief Initialize Data-Aided ML estimator
 * @param est          Uninitialized estimator
 * @param pilot_symbols Known pilot sequence
 * @param pilot_len    Pilot length
 * @return 0 on success, -1 on allocation failure
 */
int da_ml_estimator_init(da_ml_estimator_t *est,
                         const complex_double *pilot_symbols,
                         size_t pilot_len);

/**
 * @brief Estimate phase from received pilots
 * @param est      Initialized estimator
 * @param received Received symbols at pilot positions
 * @return ML phase estimate (radians)
 */
double da_ml_estimate_phase(da_ml_estimator_t *est,
                            const complex_double *received);

/**
 * @brief Free DA-ML estimator resources
 */
void da_ml_estimator_free(da_ml_estimator_t *est);

/**
 * @brief Phase unwrapping
 *
 * Corrects 2π/M cycle slips by detecting phase jumps exceeding π/M.
 * Essential for continuous phase tracking in real systems.
 *
 * @param phase_new     New phase estimate (possibly wrapped)
 * @param phase_prev    Previous unwrapped phase
 * @param M             Modulation order (ambiguity factor)
 * @return Unwrapped phase estimate
 */
double phase_unwrap(double phase_new, double phase_prev, int M);

/**
 * @brief Hard decision for M-QAM constellation
 * @param symbol        Received complex symbol
 * @param M             Modulation order (4, 16, 64)
 * @param constellation Normalized constellation points (M elements)
 * @return Index of nearest constellation point [0..M-1]
 */
int mqam_decide_symbol(complex_double symbol, int M,
                       const complex_double *constellation);

/**
 * @brief Generate normalized QAM constellation
 * @param M     Modulation order (4, 16, 64)
 * @param out   Output array (caller-allocated, M elements)
 */
void generate_qam_constellation(int M, complex_double *out);

#ifdef __cplusplus
}
#endif

#endif /* PHASE_ESTIMATION_H */
