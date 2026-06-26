/**
 * vlc_ofdm.h — Optical OFDM for VLC: DCO-OFDM, ACO-OFDM
 *
 * Implements DCO-OFDM (DC-biased Optical OFDM) and ACO-OFDM
 * (Asymmetrically Clipped Optical OFDM) for intensity-modulated VLC.
 *
 * Key principle: IM/DD requires real, non-negative signals.
 * OFDM must be adapted: Hermitian symmetry + DC bias (DCO) or
 * clipping at zero (ACO).
 *
 * References:
 *   - Armstrong, "OFDM for Optical Communications", JLT 2009
 *   - Dissanayake & Armstrong, "Comparison of ACO-OFDM, DCO-OFDM
 *     and ADO-OFDM in IM/DD Systems", JLT 2013
 *   - IEEE 802.15.7-2018 Section 17 (OFDM PHY)
 *   - Elgala et al., "OFDM Visible Light Wireless Communication
 *     Based on White LEDs", VTC 2007
 *
 * Knowledge:
 *   L2: IM/DD compatible OFDM
 *   L3: IFFT/FFT, Hermitian symmetry, complex→real
 *   L4: OFDM capacity for VLC
 *   L5: DCO-OFDM, ACO-OFDM algorithms
 *   L6: Complete OFDM-VLC link
 *   L8: ADO-OFDM, Flip-OFDM
 */

#ifndef VLC_OFDM_H
#define VLC_OFDM_H

#include "vlc_common.h"
#include <stddef.h>
#include <complex.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ── OFDM Core ─────────────────────────────────────────────────────── */

/**
 * Initialize OFDM configuration with a standard IEEE 802.15.7 profile.
 *
 * PHY III OFDM profiles:
 *   - 64 subcarriers, 48 data, 4 pilots, CP=16
 *   - 128 subcarriers, 96 data, 8 pilots, CP=32
 *   - 512 subcarriers, 384 data, 32 pilots, CP=128
 *
 * @param ofdm         config struct
 * @param n_subcarriers FFT size
 * @param cp_len       cyclic prefix length
 * @param mod_order    QAM order (4=QPSK, 16=16QAM, 64=64QAM)
 * @param bandwidth    total signal bandwidth (Hz)
 */
void vlc_ofdm_init(vlc_ofdm_config_t *ofdm, int n_subcarriers,
                    int cp_len, int mod_order, double bandwidth);

/**
 * Map data bits to complex QAM symbols on OFDM subcarriers.
 *
 * For VLC (real output), enforces Hermitian symmetry:
 *   X[N-k] = X*[k] for k = 1..N/2-1
 *   X[0] = X[N/2] = 0 (DC and Nyquist set to 0)
 *
 * L3: Hermitian symmetry — the key mathematical constraint for
 *     generating real-valued OFDM signals for IM/DD.
 *
 * @param ofdm       OFDM config
 * @param bits_in    input data bits
 * @param n_bits     number of bits (must match n_data_carriers * log2(M))
 * @param freq_out   frequency-domain symbols (N_FFT complex)
 */
void vlc_ofdm_map_subcarriers(const vlc_ofdm_config_t *ofdm,
                               const uint8_t *bits_in, int n_bits,
                               vlc_complex_t *freq_out);

/**
 * Perform IFFT to generate time-domain OFDM samples.
 *
 * L5: Core OFDM modulation step.
 *
 * @param n_fft     FFT size (power of 2)
 * @param freq_in   frequency-domain symbols
 * @param time_out  time-domain samples (real-valued)
 */
void vlc_ofdm_ifft(int n_fft, const vlc_complex_t *freq_in, double *time_out);

/**
 * Add cyclic prefix to OFDM symbol.
 *
 * @param n_fft          FFT size
 * @param cp_len         cyclic prefix length
 * @param symbol_in      time-domain OFDM symbol (n_fft samples)
 * @param symbol_out     output with CP (n_fft + cp_len samples)
 */
void vlc_ofdm_add_cp(int n_fft, int cp_len,
                      const double *symbol_in, double *symbol_out);

/**
 * Remove cyclic prefix from received OFDM symbol.
 *
 * @param n_fft        FFT size
 * @param cp_len       cyclic prefix length
 * @param symbol_in    received symbol with CP
 * @param symbol_out   symbol without CP (n_fft samples)
 */
void vlc_ofdm_remove_cp(int n_fft, int cp_len,
                         const double *symbol_in, double *symbol_out);

/**
 * Perform FFT for OFDM demodulation.
 *
 * @param n_fft     FFT size
 * @param time_in   time-domain samples
 * @param freq_out  frequency-domain complex symbols
 */
void vlc_ofdm_fft(int n_fft, const double *time_in, vlc_complex_t *freq_out);

/**
 * Demap QAM symbols from frequency domain back to bits.
 *
 * Uses minimum-distance detection.
 *
 * @param ofdm       OFDM config
 * @param freq_in    received frequency-domain symbols
 * @param bits_out   output data bits
 * @param n_bits     number of bits to extract
 */
void vlc_ofdm_demap_subcarriers(const vlc_ofdm_config_t *ofdm,
                                 const vlc_complex_t *freq_in,
                                 uint8_t *bits_out, int n_bits);

/* ── DCO-OFDM ──────────────────────────────────────────────────────── */

/**
 * Add DC bias and clip to produce non-negative signal.
 *
 * DCO-OFDM: adds DC bias B_DC to make signal mostly non-negative,
 * then hard-clips any remaining negative samples to 0.
 *
 * B_DC is typically set as: mu * sigma_x, where sigma_x is
 * the standard deviation of the OFDM time-domain signal
 * and mu is a bias factor (typically 7dB -> mu ~2.24 for ~0.1% clipping).
 *
 * L5: DCO-OFDM adds DC bias — power-inefficient but simple.
 *
 * @param samples       input/output time-domain samples
 * @param n_samples     number of samples
 * @param dc_bias       DC bias level
 * @param clip_high     upper clipping limit (or 0 for no upper clip)
 * @return              clipping distortion power = sum of (clipped)^2
 */
double vlc_dco_ofdm_bias_clip(double *samples, int n_samples,
                               double dc_bias, double clip_high);

/**
 * DCO-OFDM full modulator: bits -> real non-negative time-domain signal.
 *
 * @param ofdm       config
 * @param bits_in    input bits
 * @param n_bits     number of bits
 * @param signal_out output time-domain signal (n_fft + cp_len samples per symbol)
 * @param n_symbols  output: number of OFDM symbols generated
 */
void vlc_dco_ofdm_modulate(const vlc_ofdm_config_t *ofdm,
                            const uint8_t *bits_in, int n_bits,
                            double *signal_out, int *n_symbols);

/**
 * DCO-OFDM full demodulator: time-domain signal -> bits.
 *
 * @param ofdm       config
 * @param signal_in  received time-domain signal
 * @param n_samples  total samples
 * @param bits_out   output bits (caller-allocated)
 * @param n_bits     output number of bits decoded
 */
void vlc_dco_ofdm_demodulate(const vlc_ofdm_config_t *ofdm,
                              const double *signal_in, int n_samples,
                              uint8_t *bits_out, int *n_bits);

/* ── ACO-OFDM ──────────────────────────────────────────────────────── */

/**
 * ACO-OFDM: clip negative values to zero (no DC bias).
 *
 * Only odd subcarriers carry data. Even subcarriers are zero.
 * Clipping at zero produces distortion that falls only on even
 * subcarriers — preserving data on odd subcarriers.
 *
 * This is power-efficient because no DC bias is wasted on the
 * optical carrier.
 *
 * L5: ACO-OFDM — twice as power-efficient as DCO-OFDM for same
 *     bit rate, at the cost of half the spectral efficiency.
 *
 * @param samples    input/output time-domain samples
 * @param n_samples  number of samples
 * @return           clipping noise power
 */
double vlc_aco_ofdm_clip(double *samples, int n_samples);

/**
 * ACO-OFDM subcarrier mapping (odd subcarriers only).
 *
 * @param ofdm     config
 * @param bits_in  input bits
 * @param n_bits   number of bits
 * @param freq_out frequency-domain (zeros on even subcarriers)
 */
void vlc_aco_ofdm_map(const vlc_ofdm_config_t *ofdm,
                       const uint8_t *bits_in, int n_bits,
                       vlc_complex_t *freq_out);

/**
 * ACO-OFDM full modulator.
 */
void vlc_aco_ofdm_modulate(const vlc_ofdm_config_t *ofdm,
                            const uint8_t *bits_in, int n_bits,
                            double *signal_out, int *n_symbols);

/**
 * ACO-OFDM full demodulator.
 */
void vlc_aco_ofdm_demodulate(const vlc_ofdm_config_t *ofdm,
                              const double *signal_in, int n_samples,
                              uint8_t *bits_out, int *n_bits);

/* ── QAM Mapping Utilities ─────────────────────────────────────────── */

/**
 * Map bits to a single M-QAM symbol using Gray mapping.
 *
 * L5: Gray-coded QAM — the standard for OFDM subcarrier modulation.
 *
 * @param bits     input bits (log2(M) bits, packed as uint8_t array)
 * @param M        QAM order (4, 16, 64)
 * @return         complex QAM symbol (normalized to unit average power)
 */
vlc_complex_t vlc_qam_map(const uint8_t *bits, int M);

/**
 * Demap a QAM symbol to bits using minimum Euclidean distance.
 *
 * @param symbol   received complex symbol
 * @param M        QAM order
 * @param bits_out output bits (log2(M) bits)
 */
void vlc_qam_demap(vlc_complex_t symbol, int M, uint8_t *bits_out);

/**
 * Compute EVM (Error Vector Magnitude) between reference and received symbols.
 *
 * EVM_rms = sqrt( mean(|S_ref - S_rx|^2) / mean(|S_ref|^2) ) * 100%
 *
 * @param ref       reference QAM symbols
 * @param rx        received QAM symbols
 * @param n_symbols number of symbols
 * @return          EVM in percent
 */
double vlc_evm(const vlc_complex_t *ref, const vlc_complex_t *rx, int n_symbols);

/**
 * Estimate SNR from EVM.
 *
 * SNR_dB ≈ -20 * log10(EVM / 100)
 *
 * @param evm_percent  EVM in percent
 * @return             estimated SNR in dB
 */
double vlc_evm_to_snr(double evm_percent);

#ifdef __cplusplus
}
#endif

#endif /* VLC_OFDM_H */
