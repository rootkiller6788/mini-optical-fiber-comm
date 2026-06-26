/**
 * @file coherent_constellation.h
 * @brief Constellation mapping, demapping, and quality metrics for coherent
 *        optical modulation formats
 *
 * Modern coherent optical systems use advanced modulation formats to
 * achieve high spectral efficiency. The most common formats are:
 *
 *   DP-QPSK:   4 bits/symbol (2 bits × 2 polarizations) — 100G systems
 *   DP-16QAM:  8 bits/symbol — 200G systems
 *   DP-64QAM:  12 bits/symbol — 400G/600G systems
 *   DP-256QAM: 16 bits/symbol — 800G systems (with probabilistic shaping)
 *
 * Reference:
 *   - Agrawal, G.P. (2021), "Fiber-Optic Communication Systems", Ch. 10
 *   - Winzer, P.J. (2014), "High-spectral-efficiency optical modulation
 *     formats," JLT, vol. 32, no. 16.
 *   - Roberts, K. et al. (2009), "Performance of dual-polarization QPSK
 *     for optical transport systems," JLT, vol. 27, no. 16.
 */

#ifndef COHERENT_CONSTELLATION_H
#define COHERENT_CONSTELLATION_H

#include <stddef.h>
#include <stdint.h>
#include <complex.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef double complex complex_double;

/*----------------------------------------------------------------------------
 * L1: Core Definitions — Modulation Formats
 *----------------------------------------------------------------------------*/

/**
 * @brief Modulation format descriptor
 *
 * Each format is characterized by:
 *   - bits_per_symbol (2 for QPSK, 4 for 16-QAM, 6 for 64-QAM)
 *   - Minimum Euclidean distance d_min (normalized constellation)
 *   - Peak-to-average power ratio (PAPR)
 *   - Gray coding table
 */
typedef enum {
    MOD_BPSK      = 2,     /**< Binary PSK (1 bit/sym) */
    MOD_QPSK      = 4,     /**< Quadrature PSK (2 bits/sym) */
    MOD_8QAM      = 8,     /**< 8-QAM (3 bits/sym, non-square) */
    MOD_16QAM     = 16,    /**< Square 16-QAM (4 bits/sym) */
    MOD_32QAM     = 32,    /**< Cross 32-QAM (5 bits/sym) */
    MOD_64QAM     = 64,    /**< Square 64-QAM (6 bits/sym) */
    MOD_128QAM    = 128,   /**< Cross 128-QAM (7 bits/sym) */
    MOD_256QAM    = 256,   /**< Square 256-QAM (8 bits/sym) */
    MOD_1024QAM   = 1024   /**< Square 1024-QAM (10 bits/sym) */
} modulation_format_t;

typedef struct {
    modulation_format_t format;          /**< Modulation format */
    int    M;                             /**< Constellation order */
    int    bits_per_symbol;               /**< Bits per 2D symbol */
    double d_min;                         /**< Minimum Euclidean distance (normalized) */
    double avg_power;                     /**< Average power (normalized: 1.0) */
    double peak_power;                    /**< Peak power */
    double papr_db;                       /**< PAPR = 10*log10(peak/avg) */
    double spectral_efficiency;           /**< bits/s/Hz (Nyquist WDM) */
    double osnr_sensitivity_db;           /**< Required OSNR for BER=10⁻³ (dB, 0.1 nm) */
    complex_double *constellation;        /**< Array of M constellation points */
    uint8_t        *gray_map;             /**< Gray bit mapping [M * bps] */
} constellation_t;

/**
 * @brief Initialize constellation for a given modulation format
 * @param con       Uninitialized constellation struct
 * @param format    Modulation format
 * @return 0 on success, -1 on allocation failure
 */
int constellation_init(constellation_t *con, modulation_format_t format);

/**
 * @brief Free constellation resources
 */
void constellation_free(constellation_t *con);

/*----------------------------------------------------------------------------
 * L2: Core Concepts — Decision & Demapping
 *----------------------------------------------------------------------------*/

/**
 * @brief Minimum Euclidean distance symbol decision
 *
 * Finds the nearest constellation point to the received symbol:
 *   d̂ = argmin_{c∈C} |y - c|²
 *
 * @param con Constellation
 * @param y   Received complex symbol
 * @return Index of nearest constellation point [0..M-1]
 */
int constellation_decide(const constellation_t *con, complex_double y);

/**
 * @brief Soft-decision demapping (Log-Likelihood Ratios)
 *
 * Computes LLR for each bit given the received symbol:
 *   LLR(b_i) = log( Σ_{c∈C_i⁰} exp(-|y-c|²/N₀) / Σ_{c∈C_i¹} exp(-|y-c|²/N₀) )
 *
 * Using max-log approximation:
 *   LLR(b_i) ≈ (min_{c∈C_i¹}|y-c|² - min_{c∈C_i⁰}|y-c|²) / N₀
 *
 * @param con    Constellation
 * @param y      Received symbol
 * @param N0     Noise power spectral density (linear)
 * @param llr_out Output LLR array (caller-allocated, bits_per_symbol elements)
 */
void constellation_soft_demap(const constellation_t *con, complex_double y,
                              double N0, double *llr_out);

/**
 * @brief Hard-decision bit demapping
 * @param con      Constellation
 * @param y        Received symbol
 * @param bits_out Output bits (caller-allocated, bits_per_symbol bits)
 */
void constellation_hard_demap(const constellation_t *con, complex_double y,
                              uint8_t *bits_out);

/*----------------------------------------------------------------------------
 * L3: Mathematical Structures — Constellation Properties
 *----------------------------------------------------------------------------*/

/**
 * @brief Compute mutual information (MI) for given SNR
 *
 * Under AWGN, the achievable information rate (mutual information)
 * between transmitted and received symbols:
 *   I(X;Y) = log₂(M) - E_{x,y}[ log₂( Σ_{x'} p(y|x') / p(y|x) ) ]
 *
 * This is the ultimate limit on spectral efficiency for a given
 * modulation format and SNR. MI approaches log₂(M) as SNR→∞.
 *
 * @param con   Constellation
 * @param snr   SNR per symbol (linear)
 * @param N_monte_carlo Number of Monte Carlo samples
 * @return Mutual information (bits/symbol)
 */
double constellation_mutual_information(const constellation_t *con,
                                         double snr, size_t N_monte_carlo);

/**
 * @brief Generalized Mutual Information (GMI)
 *
 * GMI is the achievable rate with a mismatched bitwise decoder
 * using LLRs, relevant to practical soft-decision FEC:
 *   GMI = Σ_{i=1}^{m} I(B_i; LLR_i)
 *
 * @param con Constellation
 * @param snr SNR per symbol (linear)
 * @param N_monte_carlo Monte Carlo samples
 * @return GMI (bits/symbol)
 */
double constellation_gmi(const constellation_t *con, double snr,
                         size_t N_monte_carlo);

/**
 * @brief Compute EVM from received symbols
 *
 * RMS EVM:
 *   EVM(%) = 100 · √( (1/N)·Σ|y_k - d_k|² / P_ref )
 * where d_k are the decided constellation points and P_ref is the
 * reference constellation power.
 *
 * @param con      Constellation
 * @param symbols  Received symbols
 * @param n        Number of symbols
 * @return EVM in percent
 */
double compute_evm(const constellation_t *con,
                   const complex_double *symbols, size_t n);

/**
 * @brief Compute BER by comparing decided and transmitted bits
 * @param tx_bits  Transmitted bits
 * @param rx_bits  Received/demapped bits
 * @param n_bits   Number of bits
 * @return BER
 */
double compute_ber(const uint8_t *tx_bits, const uint8_t *rx_bits,
                   size_t n_bits);

/*----------------------------------------------------------------------------
 * L4: Fundamental Laws — Shannon Limits for M-QAM
 *----------------------------------------------------------------------------*/

/**
 * @brief Minimum SNR for error-free M-QAM transmission (Shannon limit)
 *
 * From Shannon's channel capacity theorem:
 *   C = log₂(1 + SNR) bits/s/Hz
 * Setting C = log₂(M):
 *   SNR_min = M - 1
 *
 * This is the theoretical minimum SNR for zero-error transmission.
 * Practical systems require 7-10 dB gap due to FEC limitations.
 *
 * @param M Constellation order
 * @return Shannon-limited SNR (linear)
 */
double shannon_limit_snr_qam(int M);

/**
 * @brief SNR gap to Shannon limit
 *
 * Given actual operating SNR and modulation order, compute the gap:
 *   gap (dB) = SNR_actual(dB) - SNR_shannon(dB)
 *
 * Modern FEC (e.g., LDPC, turbo codes) achieves ~1-2 dB gap.
 *
 * @param M           Modulation order
 * @param actual_snr  Actual operating SNR (linear)
 * @return Gap to Shannon in dB
 */
double snr_gap_to_shannon(int M, double actual_snr);

/*----------------------------------------------------------------------------
 * L5: Algorithms — Symbol Mapping & Demapping
 *----------------------------------------------------------------------------*/

/**
 * @brief Map bits to symbol using Gray coding
 * @param con    Initialized constellation
 * @param bits   Input bits (length = bits_per_symbol)
 * @return Mapped complex symbol
 */
complex_double constellation_map_bits(const constellation_t *con,
                                       const uint8_t *bits);

/**
 * @brief Demap block of symbols to bits
 * @param con      Initialized constellation
 * @param symbols  Input symbols
 * @param n        Number of symbols
 * @param bits_out Output bits (caller-allocated, n*bits_per_symbol)
 */
void constellation_demap_block(const constellation_t *con,
                               const complex_double *symbols, size_t n,
                               uint8_t *bits_out);

/**
 * @brief Add AWGN to symbols at given SNR (for simulation)
 * @param symbols     Input clean symbols
 * @param n           Number of symbols
 * @param snr_db      Signal-to-noise ratio (dB per symbol)
 * @param output      Noisy output symbols (can be same as input)
 * @param seed        PRNG seed pointer (NULL for auto)
 */
void add_awgn(const complex_double *symbols, size_t n, double snr_db,
              complex_double *output, unsigned int *seed);

/*----------------------------------------------------------------------------
 * L6: Canonical Problem — End-to-End QAM Transmission Simulation
 *----------------------------------------------------------------------------*/

/**
 * @brief Simulate end-to-end QAM coherent transmission
 *
 * This function executes a complete simulation including:
 *   1. Random bit generation (PRBS)
 *   2. Gray mapping to M-QAM symbols
 *   3. Additive white Gaussian noise (AWGN channel)
 *   4. Complex Gaussian phase noise (combined Tx+LO laser)
 *   5. Frequency offset (LO detuning)
 *   6. IQ imbalance (optional)
 *   7. Hard-decision demapping
 *   8. BER counting
 *
 * This represents a simplified coherent system model suitable for
 * algorithmic development and performance benchmarking.
 *
 * @param format         Modulation format
 * @param n_sym          Number of symbols to simulate
 * @param snr_db         SNR per symbol (dB)
 * @param linewidth      Combined laser linewidth (Hz)
 * @param symb_rate      Symbol rate (Baud)
 * @param freq_offset    Frequency offset (Hz)
 * @param gain_imb       IQ gain imbalance (linear, 1.0 = no imbalance)
 * @param phase_imb      IQ phase imbalance (rad, 0.0 = no imbalance)
 * @param ber_out        Output BER (pointer, set by function)
 * @param evm_out        Output EVM in percent (pointer, set by function)
 * @return 0 on success, -1 on error
 */
int simulate_qam_coherent(modulation_format_t format,
                          size_t n_sym, double snr_db,
                          double linewidth, double symb_rate,
                          double freq_offset,
                          double gain_imb, double phase_imb,
                          double *ber_out, double *evm_out);

/**
 * @brief OSNR-based simulation (includes optical amplifier noise model)
 *
 * In amplified systems, the dominant noise is ASE (amplified spontaneous
 * emission) from EDFA amplifiers. This is modeled as AWGN in the optical
 * field domain, which after coherent detection produces signal-ASE beat
 * noise (the dominant term) and ASE-ASE beat noise.
 *
 * @param format         Modulation format
 * @param n_sym          Number of symbols
 * @param osnr_db        OSNR (dB, 0.1 nm ref bandwidth)
 * @param symb_rate      Symbol rate (Baud)
 * @param linewidth      Combined laser linewidth (Hz)
 * @param freq_offset    Frequency offset (Hz)
 * @param ber_out        Output BER
 * @param evm_out        Output EVM (%)
 * @return 0 on success, -1 on error
 */
int simulate_qam_osnr(modulation_format_t format,
                      size_t n_sym, double osnr_db,
                      double symb_rate, double linewidth,
                      double freq_offset,
                      double *ber_out, double *evm_out);

#ifdef __cplusplus
}
#endif

#endif /* COHERENT_CONSTELLATION_H */
