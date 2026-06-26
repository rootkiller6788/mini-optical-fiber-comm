/**
 * vlc_modulation.h — VLC Baseband Modulation: OOK, PPM, PAM, PWM, VPPM
 *
 * Implements IEEE 802.15.7 PHY I/II/III modulation schemes:
 *   - OOK (On-Off Keying) with Manchester, RZ, NRZ line codes
 *   - VPPM (Variable Pulse Position Modulation) with dimming support
 *   - PAM (Pulse Amplitude Modulation) for higher spectral efficiency
 *   - PWM (Pulse Width Modulation) for simultaneous dimming and data
 *
 * References:
 *   - IEEE 802.15.7-2018, Sections 15 (PHY I), 16 (PHY II), 17 (PHY III)
 *   - Rajagopal et al., "IEEE 802.15.7 Visible Light Communication:
 *     Modulation Schemes and Dimming Support", IEEE Comm. Mag. 2012
 *   - Proakis & Salehi, "Digital Communications", 5th ed (2008), Ch.4
 *
 * Knowledge:
 *   L1: modulation order, symbol rate, dimming level
 *   L2: IM/DD compatible modulation, run-length limited codes
 *   L4: BER formulas, power efficiency
 *   L5: OOK/VPM/PAM modulator/demodulator algorithms
 *   L6: BER vs SNR for each modulation scheme
 *   L7: IEEE 802.15.7 compliant PHY
 */

#ifndef VLC_MODULATION_H
#define VLC_MODULATION_H

#include "vlc_common.h"
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* ── OOK (On-Off Keying) ───────────────────────────────────────────── */

/**
 * OOK encoder: maps bits to optical intensity levels.
 * bit=1 -> I_high, bit=0 -> I_low.
 * For Manchester coding, each bit maps to 2 chips.
 *
 * @param bits_in    input bit array (0/1)
 * @param n_bits     number of input bits
 * @param symbols_out output intensity array (caller-allocated, n_bits long)
 * @param i_high     intensity for bit '1' (normalized 0..1)
 * @param i_low      intensity for bit '0' (normalized 0..1)
 */
void vlc_ook_modulate(const uint8_t *bits_in, int n_bits,
                       double *symbols_out, double i_high, double i_low);

/**
 * OOK demodulator: threshold-based decision on received samples.
 *
 * L5: Simple threshold detector — the most fundamental VLC demodulator.
 *
 * Decision threshold = (I_high + I_low) / 2.
 *
 * @param samples_in  received intensity samples
 * @param n_samples   number of samples
 * @param bits_out    output bit array (caller-allocated, n_samples long)
 * @param threshold   decision threshold; if <= 0, auto-calculated
 */
void vlc_ook_demodulate(const double *samples_in, int n_samples,
                         uint8_t *bits_out, double threshold);

/**
 * Compute theoretical BER for OOK under AWGN.
 *
 * BER = Q( sqrt(E_b / N_0) ) (bipolar equivalent)
 * For unipolar OOK (IM/DD), E_b = P_r^2 / R_b,
 * effectively BER = Q( sqrt(SNR_elec / 2) ).
 *
 * @param snr_elec  electrical SNR (linear)
 * @return          theoretical BER
 */
double vlc_ook_ber_theory(double snr_elec);

/**
 * Compute required SNR for a target BER with OOK.
 *
 * SNR_req = 2 * [Q^{-1}(BER_target)]^2
 *
 * @param ber_target  target BER
 * @return            required electrical SNR (linear)
 */
double vlc_ook_snr_required(double ber_target);

/* ── PAM (Pulse Amplitude Modulation) ──────────────────────────────── */

/**
 * M-PAM modulator: maps m-bit symbols to M=2^m intensity levels.
 *
 * Levels are uniformly spaced between i_min and i_max.
 *
 * @param bits_in      input bits (packed as sequential bit pairs, etc.)
 * @param n_symbols    number of M-PAM symbols to generate
 * @param m_bits       bits per symbol (1=2-PAM, 2=4-PAM, 3=8-PAM)
 * @param symbols_out  output intensity levels
 * @param i_min        minimum intensity (symbol 0)
 * @param i_max        maximum intensity (symbol M-1)
 */
void vlc_pam_modulate(const uint8_t *bits_in, int n_symbols, int m_bits,
                       double *symbols_out, double i_min, double i_max);

/**
 * M-PAM demodulator: minimum-distance decision.
 *
 * L5: ML detection for PAM — thresholds at midpoints between levels.
 *
 * @param samples_in  received samples
 * @param n_symbols   number of symbols
 * @param m_bits      bits per symbol
 * @param bits_out    output bits (n_symbols * m_bits bits)
 * @param i_min       minimum level from modulator
 * @param i_max       maximum level from modulator
 */
void vlc_pam_demodulate(const double *samples_in, int n_symbols, int m_bits,
                         uint8_t *bits_out, double i_min, double i_max);

/**
 * Theoretical BER for M-PAM under AWGN (Gray coding approximation).
 *
 * BER ≈ (M-1)/(M*log2(M)) * erfc( sqrt(3*log2(M)*SNR_elec / (M^2-1)) )
 *
 * @param snr_elec  electrical SNR (linear)
 * @param M         number of levels (2, 4, 8, 16)
 * @return          approximate BER
 */
double vlc_pam_ber_theory(double snr_elec, int M);

/* ── VPPM (Variable Pulse Position Modulation) ─────────────────────── */

/**
 * IEEE 802.15.7 VPPM modulator with dimming control.
 *
 * VPPM uses 2-PPM where the pulse width determines dimming level.
 * Duty cycle = dimming level d in [0, 1].
 * Bit '0': pulse in first half of symbol period
 * Bit '1': pulse in second half of symbol period
 *
 * L6: VPPM is the IEEE 802.15.7 PHY I mandatory mode.
 *
 * @param bits_in      input bits
 * @param n_bits       number of bits
 * @param symbols_out  output intensity array (2*n_bits for Manchester-style)
 * @param dimming      dimming level in [0, 1]
 * @param samples_per_bit samples per bit period
 * @param i_peak       peak intensity
 */
void vlc_vppm_modulate(const uint8_t *bits_in, int n_bits,
                        double *symbols_out, double dimming,
                        int samples_per_bit, double i_peak);

/**
 * VPPM demodulator: energy detection in each half-symbol.
 *
 * Decision: compare energy in first half vs second half of each symbol.
 *
 * @param samples_in   received samples
 * @param n_samples    total samples (must be n_bits * samples_per_bit)
 * @param bits_out     output bits
 * @param n_bits       number of bits to decode
 * @param samples_per_bit samples per symbol
 */
void vlc_vppm_demodulate(const double *samples_in, int n_samples,
                          uint8_t *bits_out, int n_bits, int samples_per_bit);

/* ── PWM Dimming with Data ─────────────────────────────────────────── */

/**
 * Simultaneous PWM dimming and OOK data transmission.
 *
 * Symbol period T is divided: dimming is set by average duty cycle,
 * data modulates instantaneous intensity within ON periods.
 *
 * L6: Practical LED lighting + communication — fundamental trade-off.
 *
 * @param bits_in       data bits
 * @param n_bits        number of data bits
 * @param dimming_level desired dimming (0..1)
 * @param pwm_period    PWM period in samples
 * @param samples_out   output samples (n_bits * pwm_period length)
 */
void vlc_pwm_ook_modulate(const uint8_t *bits_in, int n_bits,
                           double dimming_level, int pwm_period,
                           double *samples_out);

/* ── Line Coding (Run-Length Limited) ──────────────────────────────── */

/**
 * Manchester encoder: each bit -> 2 chips.
 * bit '0' -> [1, 0] (high-low)
 * bit '1' -> [0, 1] (low-high)
 *
 * Ensures DC balance and clock recovery — required by IEEE 802.15.7 PHY I.
 *
 * @param bits_in    input bits
 * @param n_bits     number of input bits
 * @param chips_out  output chips (2 * n_bits)
 */
void vlc_manchester_encode(const uint8_t *bits_in, int n_bits,
                            double *chips_out);

/**
 * Manchester decoder: majority or correlation-based decision.
 */
void vlc_manchester_decode(const double *chips_in, int n_chips,
                            uint8_t *bits_out);

/**
 * 4B6B line code encoder: maps 4-bit nibbles to 6-bit codes
 * with guaranteed DC balance and run-length ≤ 4.
 * Used by IEEE 802.15.7 PHY II for flicker mitigation.
 *
 * @param nibbles_in   4-bit nibbles (packed as uint8_t, 0..15)
 * @param n_nibbles    number of nibbles
 * @param codes_out    6-bit codes (n_nibbles * 6 bits)
 */
void vlc_4b6b_encode(const uint8_t *nibbles_in, int n_nibbles,
                      uint8_t *codes_out);

/**
 * 4B6B decoder: inverse lookup table.
 */
void vlc_4b6b_decode(const uint8_t *codes_in, int n_codes,
                      uint8_t *nibbles_out);

/**
 * 8B10B encoder for VLC (simplified, subset of IEEE 802.15.7 PHY III).
 * Maps 8-bit data bytes to 10-bit DC-balanced codes.
 *
 * @param bytes_in    input bytes
 * @param n_bytes     number of bytes
 * @param codes_out   10-bit codes (n_bytes * 10 bits)
 * @param running_disparity pointer to running disparity state
 */
void vlc_8b10b_encode(const uint8_t *bytes_in, int n_bytes,
                       uint8_t *codes_out, int *running_disparity);

/**
 * 8B10B decoder.
 */
void vlc_8b10b_decode(const uint8_t *codes_in, int n_codes,
                       uint8_t *bytes_out);

/* ── Utility ───────────────────────────────────────────────────────── */

/**
 * Pack bits (0/1 per byte) into packed uint8_t array.
 * MSB first within each byte.
 *
 * @param bits_in    unpacked bits (one per byte, value 0 or 1)
 * @param n_bits     number of bits
 * @param bytes_out  packed bytes (ceil(n_bits/8) bytes)
 */
void vlc_pack_bits(const uint8_t *bits_in, int n_bits, uint8_t *bytes_out);

/**
 * Unpack bytes into bit array (one per byte).
 */
void vlc_unpack_bits(const uint8_t *bytes_in, int n_bytes,
                      uint8_t *bits_out, int n_bits);

/**
 * Generate pseudo-random binary sequence (PRBS-7) for BER testing.
 * Polynomial: x^7 + x^6 + 1 (ITU-T O.150).
 *
 * @param seed    initial seed (non-zero, updated after call)
 * @param n_bits  number of bits to generate
 * @param bits_out output array (caller-allocated)
 */
void vlc_prbs7_generate(uint8_t *seed, int n_bits, uint8_t *bits_out);

/**
 * Count bit errors between two bit sequences.
 *
 * @param ref    reference bit sequence
 * @param test   test bit sequence
 * @param n_bits number of bits
 * @return       number of bit errors
 */
long vlc_count_bit_errors(const uint8_t *ref, const uint8_t *test, int n_bits);

#ifdef __cplusplus
}
#endif

#endif /* VLC_MODULATION_H */
