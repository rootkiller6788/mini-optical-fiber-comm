/**
 * @file coherent_detection.h
 * @brief Core coherent optical detection definitions and structures
 *
 * Reference: Kikuchi, K. (2016), "Fundamentals of Coherent Optical Fiber
 * Communications", Academic Press; Agrawal, G.P. (2021), "Fiber-Optic
 * Communication Systems", 6th ed., Wiley.
 *
 * Coherent detection mixes the received optical signal with a local
 * oscillator (LO) laser, producing a beat signal that preserves both
 * amplitude and phase information. This enables advanced modulation
 * formats (QPSK, 16-QAM, 64-QAM) and electronic dispersion compensation.
 *
 * Key physical principles:
 *   - Photocurrent: I(t) ∝ |E_s(t) + E_LO|²
 *   - Balanced detection cancels LO relative intensity noise (RIN)
 *   - Phase diversity via 90° optical hybrid separates I/Q components
 *   - Polarization diversity recovers both X and Y polarizations
 */

#ifndef COHERENT_DETECTION_H
#define COHERENT_DETECTION_H

#include <stdint.h>
#include <stddef.h>
#include <complex.h>

#ifdef __cplusplus
extern "C" {
#endif

/*----------------------------------------------------------------------------
 * L1: Core Definitions
 *----------------------------------------------------------------------------*/

/**
 * @brief Complex optical field sample (baseband representation)
 *
 * The complex envelope A(t) represents a narrowband optical field:
 *   E(t) = Re{ A(t) * exp(j*ω_c*t) }
 * where ω_c is the optical carrier frequency (~193 THz for 1550 nm).
 * In baseband processing, we work with A(t) sampled at the symbol rate
 * or at 2 samples/symbol.
 */
typedef double complex complex_double;

/**
 * @brief Polarization-diversity complex sample pair
 *
 * A coherent receiver with polarization diversity recovers both
 * X and Y polarization components. The Jones vector J = [Ex; Ey]
 * fully describes the optical field state.
 */
typedef struct {
    complex_double x;  /**< X-polarization (TE) component */
    complex_double y;  /**< Y-polarization (TM) component */
} pol_field_t;

/**
 * @brief Coherent receiver configuration parameters
 *
 * Defines the operating parameters of an intradyne (or heterodyne/
 * homodyne) coherent receiver. The LO frequency relative to the
 * signal carrier determines the detection type:
 *   - f_IF = 0:   Homodyne detection
 *   - f_IF < Rs:  Intradyne detection (most common in practice)
 *   - f_IF > 2Rs: Heterodyne detection
 */
typedef struct {
    double lo_power_dbm;        /**< Local oscillator power (dBm) */
    double lo_frequency_ghz;    /**< LO laser frequency (GHz, ~193100) */
    double signal_frequency_ghz;/**< Signal carrier frequency (GHz) */
    double symbol_rate_gbaud;   /**< Symbol rate (GBaud) */
    double samples_per_symbol;  /**< ADC samples per symbol (typ. 2) */
    double photodiode_responsivity; /**< PD responsivity (A/W, typ. 0.8-1.0) */
    double pd_dark_current_na;  /**< Dark current (nA) */
    double receiver_bandwidth_ghz; /**< Receiver electrical bandwidth (GHz) */
    double noise_figure_db;     /**< Receiver electrical noise figure (dB) */
    int    balanced_detection;  /**< 1=balanced (default), 0=single-ended */
    int    polarization_diversity; /**< 1=dual-pol, 0=single-pol */
} coherent_rx_config_t;

/**
 * @brief Optical signal-to-noise ratio metrics
 *
 * OSNR is the key performance metric for optically amplified systems.
 * It is conventionally measured over a 0.1 nm (12.5 GHz at 1550 nm)
 * noise bandwidth and referenced to both polarizations.
 */
typedef struct {
    double osnr_db;             /**< OSNR (dB), 0.1 nm ref. bandwidth */
    double snr_elec_db;         /**< Electrical SNR after detection (dB) */
    double ber;                 /**< Bit error rate */
    double q_factor_db;         /**< Q² factor (dB), Q²(dB) = 20*log10(Q_linear) */
    double evm_percent;         /**< Error vector magnitude (%) */
    double mer_db;              /**< Modulation error ratio (dB) */
} signal_quality_t;

/**
 * @brief Laser phase noise model parameters
 *
 * Semiconductor lasers exhibit phase noise described by a Wiener
 * (random walk) process. The Lorentzian linewidth Δν is the FWHM
 * of the optical power spectrum:
 *   σ²_Δφ = 2π · Δν · T_s
 * where T_s is the symbol period.
 */
typedef struct {
    double linewidth_khz;       /**< Combined Tx+LO laser linewidth (kHz) */
    double phase_noise_variance;/**< Variance per symbol: 2π·Δν·T_s (rad²) */
    double coherence_time_ns;   /**< Coherence time τ_c = 1/(π·Δν) (ns) */
} phase_noise_model_t;

/*----------------------------------------------------------------------------
 * L2: Core Concepts — Detection Types
 *----------------------------------------------------------------------------*/

/** Detection mode classification */
typedef enum {
    DETECT_HOMODYNE = 0,    /**< f_LO = f_carrier (phase-locked) */
    DETECT_INTRODYNE,       /**< |f_LO - f_c| < R_s */
    DETECT_HETERODYNE       /**< |f_LO - f_c| > 2*R_s */
} detection_mode_t;

/**
 * @brief Determine detection mode from frequencies and symbol rate
 * @param f_lo    LO frequency (Hz)
 * @param f_sig   Signal carrier frequency (Hz)
 * @param symb_rate Symbol rate (Baud)
 * @return Detection mode classification
 */
detection_mode_t classify_detection(double f_lo, double f_sig, double symb_rate);

/*----------------------------------------------------------------------------
 * L3: Mathematical Structures — Jones & Stokes Formalisms
 *----------------------------------------------------------------------------*/

/**
 * @brief Jones matrix (2×2 complex)
 *
 * Represents a linear optical transformation on the polarization
 * state. A general lossless Jones matrix is unitary.
 * Common transformations:
 *   - Rotation: [[cos θ, -sin θ], [sin θ, cos θ]]
 *   - Retardation: [[e^{jφ/2}, 0], [0, e^{-jφ/2}]]
 *   - PDL (polarization-dependent loss): diag(√(1±ρ/2))
 */
typedef struct {
    complex_double jxx, jxy;
    complex_double jyx, jyy;
} jones_matrix_t;

/**
 * @brief Stokes vector (4 real components)
 *
 * Describes the polarization state as a point on the Poincaré sphere.
 *   S0 = |Ex|² + |Ey|²  (total power)
 *   S1 = |Ex|² - |Ey|²  (0° vs 90° linear)
 *   S2 = 2·Re{Ex·Ey*}   (45° vs 135° linear)
 *   S3 = 2·Im{Ex·Ey*}   (RHC vs LHC circular)
 * Fully polarized: S0² = S1² + S2² + S3²
 */
typedef struct {
    double s0, s1, s2, s3;
} stokes_vector_t;

/**
 * @brief Convert Jones vector to Stokes vector
 * @param field  Input optical field (Jones vector)
 * @return Stokes vector representation
 */
stokes_vector_t jones_to_stokes(pol_field_t field);

/**
 * @brief Degree of polarization
 * @param s Stokes vector
 * @return DOP ∈ [0, 1], 1 = fully polarized
 */
double degree_of_polarization(stokes_vector_t s);

/**
 * @brief Jones matrix determinant (complex)
 * @param J Jones matrix
 * @return det(J) = jxx*jyy - jxy*jyx
 */
complex_double jones_det(jones_matrix_t J);

/**
 * @brief Jones matrix inverse
 * @param J  Input Jones matrix
 * @param Ji Output inverted Jones matrix
 * @return 0 on success, -1 if singular (det ≈ 0)
 */
int jones_inverse(jones_matrix_t J, jones_matrix_t *Ji);

/**
 * @brief Create polarization rotation Jones matrix
 * @param theta Rotation angle (radians)
 * @return Rotation Jones matrix R(θ)
 */
jones_matrix_t jones_rotation(double theta);

/**
 * @brief Multiply two Jones matrices: C = A · B
 * @param A Left matrix
 * @param B Right matrix
 * @return Product matrix A·B
 */
jones_matrix_t jones_multiply(jones_matrix_t A, jones_matrix_t B);

/**
 * @brief Apply Jones matrix to polarization field
 * @param J  Jones matrix
 * @param in Input polarization field
 * @return Transformed field J·in
 */
pol_field_t jones_apply(jones_matrix_t J, pol_field_t in);

/*----------------------------------------------------------------------------
 * L4: Fundamental Laws
 *----------------------------------------------------------------------------*/

/**
 * @brief Shot noise limited SNR for coherent receiver
 *
 * In the shot-noise limit (ideal LO, no thermal noise):
 *   SNR = (R·P_LO·P_sig·T_s) / (q·R·P_LO) = P_sig·T_s / q
 * More practically, with dual-polarization balanced receiver:
 *   SNR = 2·R²·P_sig·P_LO / (2q·R·P_LO + N_th)·B_e
 *
 * @param cfg    Receiver configuration
 * @param P_sig  Signal optical power (W)
 * @return SNR (linear, not dB)
 */
double shot_noise_snr(coherent_rx_config_t cfg, double P_sig);

/**
 * @brief BER for QPSK with additive white Gaussian noise
 *
 * Coherent QPSK achieves theoretical BER:
 *   BER = 0.5·erfc(√(SNR/2))
 * which is 3 dB better than differentially-encoded QPSK.
 * Each symbol carries 2 bits; Gray coding yields BER ≈ SER/2.
 *
 * @param snr_linear Electrical SNR per symbol (linear)
 * @return Theoretical BER for QPSK
 */
double ber_qpsk_coherent(double snr_linear);

/**
 * @brief BER for M-QAM with square constellation (AWGN)
 *
 * For M-QAM where M = 2^(2k) and square constellation:
 *   P_b ≈ 4/k · (1 - 1/√M) · Q(√(3·SNR/(M-1)))
 * This is the standard Gray-coded BER approximation.
 *
 * @param M          Constellation order (4, 16, 64, 256)
 * @param snr_linear SNR per symbol (linear)
 * @return Approximate BER
 */
double ber_mqam_coherent(int M, double snr_linear);

/**
 * @brief OSNR to electrical SNR conversion
 *
 * For an optically pre-amplified coherent receiver:
 *   SNR_elec = (OSNR / B_ref) · B_symb
 *   B_ref = 12.5 GHz (0.1 nm reference bandwidth)
 * With dual-polarization, each polarization sees half the OSNR.
 *
 * @param osnr_db   OSNR (dB, 0.1 nm ref. bandwidth)
 * @param symb_rate Symbol rate (Baud)
 * @return Electrical SNR (linear)
 */
double osnr_to_snr(double osnr_db, double symb_rate);

/*----------------------------------------------------------------------------
 * L5: Algorithms — DSP Chain Initialization
 *----------------------------------------------------------------------------*/

/**
 * @brief Coherent receiver DSP state
 *
 * This structure holds the complete state of the receiver DSP chain:
 *  1. Deskew / orthonormalization (IQ imbalance correction)
 *  2. Chromatic dispersion compensation (static EQ)
 *  3. Clock recovery / timing recovery
 *  4. Adaptive equalization (polarization demux + PMD)
 *  5. Frequency offset estimation & compensation
 *  6. Carrier phase estimation & recovery
 *  7. Symbol decision & BER counting
 */
typedef struct {
    /* Configuration */
    coherent_rx_config_t   config;
    int                    modulation_order;   /**< 4=QPSK, 16=16-QAM, etc. */
    size_t                 block_size;         /**< DSP block size (samples) */

    /* Frequency recovery state */
    double                 freq_offset_est_hz; /**< Estimated frequency offset */
    double                 freq_offset_var;    /**< Frequency estimate variance */
    complex_double         freq_comp_phasor;   /**< Current compensation phasor */

    /* Phase recovery state */
    int                    phase_est_method;   /**< 0=VV, 1=BPS, 2=DD-PLL */
    double                 phase_est;          /**< Current phase estimate (rad) */
    double                 phase_noise_residual; /**< Residual phase noise var */

    /* Performance monitoring */
    signal_quality_t       quality;
    size_t                 symbol_count;       /**< Total processed symbols */
    size_t                 error_count;        /**< Total bit errors */

    /* Internal buffers (allocated at init) */
    complex_double        *iq_buffer;          /**< Input sample buffer */
    complex_double        *freq_comp_buffer;   /**< After frequency comp. */
    complex_double        *phase_comp_buffer;  /**< After phase comp. */
    uint8_t               *decided_bits;       /**< Decided bit stream */
    size_t                 buffer_capacity;
} coherent_dsp_state_t;

/**
 * @brief Initialize coherent receiver DSP state
 * @param state         Uninitialized state struct
 * @param cfg           Receiver configuration
 * @param mod_order     Modulation order (4, 16, 64, 256)
 * @param block_size    DSP processing block size
 * @return 0 on success, -1 on allocation failure
 */
int coherent_dsp_init(coherent_dsp_state_t *state,
                      coherent_rx_config_t cfg,
                      int mod_order,
                      size_t block_size);

/**
 * @brief Release coherent receiver DSP resources
 * @param state Initialized DSP state
 */
void coherent_dsp_free(coherent_dsp_state_t *state);

/**
 * @brief Process one block of samples through the full DSP chain
 *
 * This function implements the complete coherent receiver DSP pipeline:
 *  1. IQ imbalance correction (Gram-Schmidt orthogonalization)
 *  2. Chromatic dispersion compensation (frequency-domain)
 *  3. Adaptive MIMO equalization (constant modulus algorithm)
 *  4. Frequency offset estimation (FFT-based or differential)
 *  5. Carrier phase recovery (Viterbi-Viterbi or blind phase search)
 *  6. Symbol decision and BER counting
 *
 * @param state    Initialized DSP state (updated in-place)
 * @param samples  Input complex samples (block_size pairs)
 * @param n_input  Number of input samples
 * @return Number of symbols decided, -1 on error
 */
int coherent_dsp_process_block(coherent_dsp_state_t *state,
                               const complex_double *samples,
                               size_t n_input);

/**
 * @brief Get current BER estimate
 * @param state DSP state
 * @return BER (if enough symbols processed), -1 if insufficient data
 */
double coherent_dsp_get_ber(const coherent_dsp_state_t *state);

/**
 * @brief Get current EVM estimate
 *
 * Error Vector Magnitude is defined as:
 *   EVM_RMS(%) = 100 · √( Σ|s_rx - s_ideal|² / Σ|s_ideal|² )
 *
 * @param state DSP state
 * @return EVM percent, -1 if insufficient data
 */
double coherent_dsp_get_evm(const coherent_dsp_state_t *state);

/*----------------------------------------------------------------------------
 * Utility: dB conversions
 *----------------------------------------------------------------------------*/

static inline double db_to_linear(double db) { return pow(10.0, db / 10.0); }
static inline double linear_to_db(double lin) { return 10.0 * log10(lin); }

/*----------------------------------------------------------------------------
 * L6: Canonical Modulation Demodulation
 *----------------------------------------------------------------------------*/

/**
 * @brief Ideal coherent QPSK receiver (no impairments)
 *
 * Demodulates QPSK symbols from received complex samples assuming
 * perfect synchronization (no frequency offset, no phase noise,
 * no timing error). Uses Gray mapping: 00→1+j, 01→-1+j, 11→-1-j, 10→1-j.
 *
 * @param samples  Input complex samples
 * @param n        Number of samples
 * @param bits_out Output bit stream (2*n bits, allocated by caller)
 * @return 0 on success, -1 on null pointer
 */
int coherent_qpsk_demod(const complex_double *samples, size_t n,
                        uint8_t *bits_out);

/**
 * @brief Ideal coherent 16-QAM receiver (no impairments)
 *
 * Demodulates 16-QAM using Gray mapping and ideal decision boundaries.
 *
 * @param samples  Input complex samples
 * @param n        Number of samples
 * @param bits_out Output bit stream (4*n bits, allocated by caller)
 * @return 0 on success, -1 on null pointer
 */
int coherent_16qam_demod(const complex_double *samples, size_t n,
                         uint8_t *bits_out);

/**
 * @brief Generate ideal QPSK constellation points
 * @param symb_idx  Symbol index [0..3]
 * @return Complex constellation point
 */
complex_double qpsk_constellation_point(int symb_idx);

/**
 * @brief Generate ideal M-QAM constellation points (square)
 * @param M         Constellation order (4, 16, 64)
 * @param symb_idx  Symbol index [0..M-1]
 * @return Complex constellation point
 */
complex_double mqam_constellation_point(int M, int symb_idx);

/**
 * @brief Generate random symbols from M-QAM constellation
 * @param M      Constellation order
 * @param n      Number of symbols to generate
 * @param out    Output array (caller-allocated, size n)
 * @param seed   Random seed pointer (can be NULL)
 */
void mqam_random_symbols(int M, size_t n, complex_double *out, unsigned int *seed);

#ifdef __cplusplus
}
#endif

#endif /* COHERENT_DETECTION_H */
