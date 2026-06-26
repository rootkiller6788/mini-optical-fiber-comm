/**
 * fiber_modulation.h — Optical Modulation Formats and Signal Generation
 *
 * Implementation of intensity-modulated (IM-DD) and coherent modulation
 * formats for optical fiber communication.
 *
 * Reference: Agrawal "Fiber-Optic Communication Systems" (5th Ed, 2021), Ch. 7-8
 *            Kikuchi, "Fundamentals of Coherent Optical Fiber Communications", JLT 2016
 *            Seimetz, "High-Order Modulation for Optical Fiber Transmission"
 *
 * L1 (Definitions): OOK, QPSK, QAM, OFDM modulation definitions
 * L2 (Core Concepts): IQ modulation, constellation diagrams, spectral efficiency
 * L5 (Algorithms): Pulse shaping, constellation mapping, coherent demodulation
 * L6 (Canonical Problems): IM-DD OOK, coherent QPSK, DP-M-QAM
 */

#ifndef FIBER_MODULATION_H
#define FIBER_MODULATION_H

#include "fiber_types.h"

/* ========================================================================
 * L1-L2: Modulation Format Specification
 * ======================================================================== */

/** Initialize a modulation specification with standard parameters */
ModulationSpec *modulation_spec_create(ModulationFormat fmt);

void modulation_spec_free(ModulationSpec *spec);

/** Get modulation format name string */
const char *modulation_format_name(ModulationFormat fmt);

/** Get spectral efficiency η = log2(M) [bits/s/Hz] (before FEC) */
double spectral_efficiency(ModulationFormat fmt);

/** Get theoretical minimum Eb/N0 for error-free communication (Shannon limit) */
double shannon_limit_eb_n0_db(double spectral_efficiency_bps_per_Hz);

/* ========================================================================
 * L2: Constellation Generation
 * ======================================================================== */

/** Generate constellation points for given format */
int constellation_generate(ModulationSpec *spec);

/** Get the minimum Euclidean distance between constellation points */
double constellation_d_min(const ModulationSpec *spec);

/** Get average symbol energy of the constellation */
double constellation_avg_energy(const ModulationSpec *spec);

/** Normalize constellation to unit average energy */
void constellation_normalize(ModulationSpec *spec);

/** Gray code for QAM constellation */
uint8_t qam_gray_encode(int index, int M);

/** Decode Gray-coded QAM symbol to bits */
void qam_gray_decode(uint8_t encoded, int M, int *bits, int nbits);

/* ========================================================================
 * L5: Pulse Shaping
 * ======================================================================== */

/**
 * Raised-cosine pulse shaping filter.
 *
 * h(t) = sinc(t/T) · cos(π·α·t/T) / (1 - (2·α·t/T)^2)
 *
 * where α ∈ [0,1] is the roll-off factor.
 */
double raised_cosine_pulse(double t, double T_symbol, double alpha);

/**
 * Root raised-cosine (RRC) pulse:
 *
 * h_RRC(t) = (4α/π√T)·(cos((1+α)πt/T) + T·sin((1-α)πt/T)/(4αt)) /
 *             (1 - (4αt/T)^2)
 *
 * Matched filter pair: RRC at TX and RX gives RC overall response.
 */
double root_raised_cosine_pulse(double t, double T_symbol, double alpha);

/**
 * Generate RRC pulse samples for filtering.
 *
 * @param samples   Output array [2*span*N_sps+1]
 * @param span      Number of symbol periods in each direction
 * @param N_sps     Samples per symbol
 * @param alpha     Roll-off factor
 */
void rrc_filter_taps(double *taps, int span, int N_sps,
                      double T_symbol, double alpha);

/**
 * Apply pulse shaping to symbol stream.
 *
 * Convolves the symbol stream with RRC filter to produce
 * continuous-time waveform samples.
 */
int pulse_shape(const SymbolStream *sym, const double *rrc_taps,
                 int N_taps, int N_sps, ComplexField *waveform);

/**
 * Matched filter receiver (RRC filter applied to received waveform).
 *
 * Output is sampled at symbol rate to recover symbols.
 */
int matched_filter(const ComplexField *waveform, int N_waveform,
                    const double *rrc_taps, int N_taps,
                    int N_sps, ComplexField *symbols_out,
                    int *N_syms_out);

/* ========================================================================
 * L5: OOK/IM-DD Modulation
 * ======================================================================== */

/**
 * Generate OOK-NRZ signal:
 *
 * s(t) = A · Σ a_k · rect((t-kT)/T)
 *
 * where a_k ∈ {0, 1} (or {0.1, 1} with finite extinction ratio).
 */
int ook_nrz_generate(OpticalSignal *sig, const uint8_t *bits, int N_bits,
                      double bit_rate_Gbps, double extinction_ratio_dB,
                      double rise_time_fraction);

/**
 * Generate OOK-RZ signal (50% duty cycle):
 *
 * s(t) = A · Σ a_k · rect((t-kT)/0.5T)
 */
int ook_rz_generate(OpticalSignal *sig, const uint8_t *bits, int N_bits,
                     double bit_rate_Gbps, double extinction_ratio_dB);

/* ========================================================================
 * L5: Coherent Modulation
 * ======================================================================== */

/**
 * Generate QPSK signal (coherent).
 *
 * s(t) = A · exp( j·π·(2·a_k + b_k)/2 )
 *
 * where a_k, b_k ∈ {0, 1} are the in-phase and quadrature bits.
 */
int qpsk_generate(OpticalSignal *sig, const uint8_t *bits, int N_bits,
                   double symbol_rate_GBd, const double *rrc_taps,
                   int N_taps, int N_sps);

/**
 * Generate M-QAM signal.
 *
 * s(t) = A · (I_k + j·Q_k)
 *
 * where I_k, Q_k ∈ {±1, ±3, ..., ±(√M-1)}
 */
int mqam_generate(OpticalSignal *sig, const uint8_t *bits, int N_bits,
                   int M, double symbol_rate_GBd,
                   const double *rrc_taps, int N_taps, int N_sps);

/**
 * Generate dual-polarization QPSK signal.
 *
 * s(t) = [E_x(t), E_y(t)]^T
 *
 * Each polarization carries independent data streams.
 */
int dp_qpsk_generate(OpticalSignal *sig_x, OpticalSignal *sig_y,
                      const uint8_t *bits, int N_bits,
                      double symbol_rate_GBd, const double *rrc_taps,
                      int N_taps, int N_sps);

/* ========================================================================
 * L5: Coherent Detection
 * ======================================================================== */

/**
 * Phase-diverse coherent receiver (single polarization).
 *
 * Receives signal mixed with LO in 90° optical hybrid,
 * outputs I and Q components after balanced photodetection.
 */
int coherent_receiver(const ComplexField *received_waveform, int N,
                       const ComplexField LO_field, double responsivity,
                       double bandwidth_GHz, double *I_out, double *Q_out);

/**
 * Carrier phase estimation using Viterbi-Viterbi algorithm.
 *
 * For QPSK: raise to 4th power, average, divide angle by 4.
 *   θ_est = (1/4)·arg( Σ (r_k)^4 )
 *
 * This works for any M-PSK using power M.
 */
double viterbi_viterbi_phase_estimate(const ComplexField *symbols,
                                       int N_syms, int M);

/**
 * Blind phase search (BPS) carrier recovery.
 *
 * Tests B test phases, selects the one minimizing distance
 * to nearest constellation point.
 */
double blind_phase_search(const ComplexField *symbols, int N_syms,
                           const ModulationSpec *spec, int B);

/**
 * Decision-directed least mean squares (DD-LMS) equalizer.
 *
 * e_k = d_k - w^T · u_k
 * w_{k+1} = w_k + μ · e_k^* · u_k
 *
 * where d_k is the nearest constellation point decision.
 */
typedef struct {
    int N_taps;
    ComplexField *w_xx;  /**< Filter weights: X_in → X_out */
    ComplexField *w_xy;  /**< Filter weights: Y_in → X_out */
    ComplexField *w_yx;  /**< Filter weights: X_in → Y_out */
    ComplexField *w_yy;  /**< Filter weights: Y_in → Y_out */
    double mu;           /**< Step size */
} DDLMS_Equalizer;

int ddlms_equalizer_alloc(DDLMS_Equalizer *eq, int N_taps, double mu);
void ddlms_equalizer_free(DDLMS_Equalizer *eq);
ComplexField ddlms_process(DDLMS_Equalizer *eq,
                            ComplexField x_in, ComplexField y_in);

/**
 * Symbol decision: find closest constellation point.
 *
 * Returns index into spec->constellation[].
 */
int symbol_decision(ComplexField received, const ModulationSpec *spec);

/** Compute EVM from received and ideal symbols */
double evm_rms_percent(const ComplexField *received,
                        const ComplexField *ideal, int N_syms);

/* ========================================================================
 * L2: OSNR-BER Lookup Tables
 * ======================================================================== */

/**
 * Theoretical BER vs SNR curves for common formats.
 *
 * Computes BER at given SNR using analytical formulas.
 */
void ber_vs_snr_curve(ModulationFormat fmt, double *snr_db, double *ber,
                       int N_points, double snr_min, double snr_max);

#endif /* FIBER_MODULATION_H */
