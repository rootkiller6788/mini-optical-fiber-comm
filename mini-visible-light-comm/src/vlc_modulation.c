/**
 * vlc_modulation.c — VLC Baseband Modulation Implementation
 * OOK, PAM, VPPM (IEEE 802.15.7 PHY I), PWM with dimming,
 * Manchester, 4B6B, 8B10B line codes, PRBS-7 BER testing.
 * L5: modulation/demodulation algorithms
 * L6: BER vs SNR for each scheme
 */

#include "vlc_modulation.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

void vlc_ook_modulate(const uint8_t *bits_in, int n_bits,
                       double *symbols_out, double i_high, double i_low)
{
    if (!bits_in || !symbols_out || n_bits <= 0) return;
    for (int i = 0; i < n_bits; i++)
        symbols_out[i] = bits_in[i] ? i_high : i_low;
}

void vlc_ook_demodulate(const double *samples_in, int n_samples,
                         uint8_t *bits_out, double threshold)
{
    if (!samples_in || !bits_out || n_samples <= 0) return;
    if (threshold <= 0.0) {
        double sum = 0.0;
        for (int i = 0; i < n_samples; i++) sum += samples_in[i];
        threshold = sum / n_samples;
    }
    for (int i = 0; i < n_samples; i++)
        bits_out[i] = (samples_in[i] >= threshold) ? 1 : 0;
}

double vlc_ook_ber_theory(double snr_elec) { return vlc_ber_ook_awgn(snr_elec); }

double vlc_ook_snr_required(double ber_target)
{
    if (ber_target <= 0.0 || ber_target >= 0.5) return INFINITY;
    double q_inv = vlc_q_inv(ber_target);
    return 2.0 * q_inv * q_inv;
}

void vlc_pam_modulate(const uint8_t *bits_in, int n_symbols, int m_bits,
                       double *symbols_out, double i_min, double i_max)
{
    if (!bits_in || !symbols_out || n_symbols <= 0 || m_bits <= 0) return;
    int M = 1 << m_bits;
    double step = (i_max - i_min) / (M - 1.0);
    for (int s = 0; s < n_symbols; s++) {
        int level = 0;
        for (int b = 0; b < m_bits; b++)
            level = (level << 1) | (bits_in[s * m_bits + b] ? 1 : 0);
        symbols_out[s] = i_min + level * step;
    }
}

void vlc_pam_demodulate(const double *samples_in, int n_symbols, int m_bits,
                         uint8_t *bits_out, double i_min, double i_max)
{
    if (!samples_in || !bits_out || n_symbols <= 0 || m_bits <= 0) return;
    int M = 1 << m_bits;
    double step = (i_max - i_min) / (M - 1.0);
    for (int s = 0; s < n_symbols; s++) {
        double val = (samples_in[s] - i_min) / step;
        int level = (int)round(val);
        if (level < 0) level = 0;
        if (level >= M) level = M - 1;
        for (int b = m_bits - 1; b >= 0; b--)
            bits_out[s * m_bits + (m_bits - 1 - b)] = (level >> b) & 1;
    }
}

double vlc_pam_ber_theory(double snr_elec, int M)
{
    if (M < 2) return 0.5;
    double log2M  = log2((double)M);
    double factor = 3.0 * log2M / (M * M - 1.0);
    double arg    = sqrt(factor * snr_elec);
    return (M - 1.0) / (M * log2M) * erfc(arg);
}

void vlc_vppm_modulate(const uint8_t *bits_in, int n_bits,
                        double *symbols_out, double dimming,
                        int samples_per_bit, double i_peak)
{
    if (!bits_in || !symbols_out || n_bits <= 0 || samples_per_bit <= 0) return;
    if (dimming < 0.0) dimming = 0.0;
    if (dimming > 1.0) dimming = 1.0;
    int pulse_width = (int)(dimming * samples_per_bit);
    if (pulse_width < 1) pulse_width = 1;
    for (int b = 0; b < n_bits; b++) {
        int offset = b * samples_per_bit;
        int half   = samples_per_bit / 2;
        for (int s = 0; s < samples_per_bit; s++)
            symbols_out[offset + s] = 0.0;
        int start = bits_in[b] ? half : 0;
        for (int s = 0; s < pulse_width && (start + s) < samples_per_bit; s++)
            symbols_out[offset + start + s] = i_peak;
    }
}

void vlc_vppm_demodulate(const double *samples_in, int n_samples,
                          uint8_t *bits_out, int n_bits, int samples_per_bit)
{
    if (!samples_in || !bits_out || n_samples <= 0
        || n_bits <= 0 || samples_per_bit <= 0) return;
    int half = samples_per_bit / 2;
    for (int b = 0; b < n_bits; b++) {
        int offset = b * samples_per_bit;
        double e0 = 0.0, e1 = 0.0;
        for (int s = 0; s < half && (offset + s) < n_samples; s++)
            e0 += samples_in[offset + s];
        for (int s = half; s < samples_per_bit && (offset + s) < n_samples; s++)
            e1 += samples_in[offset + s];
        bits_out[b] = (e1 > e0) ? 1 : 0;
    }
}

void vlc_pwm_ook_modulate(const uint8_t *bits_in, int n_bits,
                           double dimming_level, int pwm_period,
                           double *samples_out)
{
    if (!bits_in || !samples_out || n_bits <= 0 || pwm_period <= 0) return;
    if (dimming_level < 0.0) dimming_level = 0.0;
    if (dimming_level > 1.0) dimming_level = 1.0;
    int on_samples = (int)(dimming_level * pwm_period);
    if (on_samples < 1) on_samples = 1;
    for (int b = 0; b < n_bits; b++) {
        int offset = b * pwm_period;
        if (bits_in[b]) {
            for (int s = 0; s < on_samples; s++)
                samples_out[offset + s] = 1.0;
            for (int s = on_samples; s < pwm_period; s++)
                samples_out[offset + s] = 0.0;
        } else {
            int off_end = pwm_period - on_samples;
            for (int s = 0; s < off_end; s++)
                samples_out[offset + s] = 0.0;
            for (int s = off_end; s < pwm_period; s++)
                samples_out[offset + s] = 1.0;
        }
    }
}

void vlc_manchester_encode(const uint8_t *bits_in, int n_bits,
                            double *chips_out)
{
    if (!bits_in || !chips_out || n_bits <= 0) return;
    for (int i = 0; i < n_bits; i++) {
        int idx = i * 2;
        if (bits_in[i]) { chips_out[idx] = 0.0; chips_out[idx + 1] = 1.0; }
        else            { chips_out[idx] = 1.0; chips_out[idx + 1] = 0.0; }
    }
}

void vlc_manchester_decode(const double *chips_in, int n_chips,
                            uint8_t *bits_out)
{
    if (!chips_in || !bits_out || n_chips <= 0) return;
    int n_bits = n_chips / 2;
    for (int i = 0; i < n_bits; i++)
        bits_out[i] = (chips_in[i * 2 + 1] > chips_in[i * 2]) ? 1 : 0;
}

static const uint8_t tbl_4b6b[16] = {
    0x15, 0x1A, 0x25, 0x2A, 0x16, 0x29, 0x19, 0x26,
    0x31, 0x0E, 0x1C, 0x23, 0x0D, 0x32, 0x13, 0x2C
};

void vlc_4b6b_encode(const uint8_t *nibbles_in, int n_nibbles,
                      uint8_t *codes_out)
{
    if (!nibbles_in || !codes_out || n_nibbles <= 0) return;
    for (int i = 0; i < n_nibbles; i++) {
        uint8_t code = tbl_4b6b[nibbles_in[i] & 0x0F];
        for (int b = 0; b < 6; b++)
            codes_out[i * 6 + b] = (code >> (5 - b)) & 1;
    }
}

void vlc_4b6b_decode(const uint8_t *codes_in, int n_codes,
                      uint8_t *nibbles_out)
{
    if (!codes_in || !nibbles_out || n_codes <= 0) return;
    int n_nibbles = n_codes / 6;
    static uint8_t rev[64];
    static int init_done = 0;
    if (!init_done) {
        for (int i = 0; i < 64; i++) rev[i] = 0xFF;
        for (int i = 0; i < 16; i++) rev[tbl_4b6b[i] & 0x3F] = (uint8_t)i;
        init_done = 1;
    }
    for (int i = 0; i < n_nibbles; i++) {
        uint8_t code = 0;
        for (int b = 0; b < 6; b++)
            code = (uint8_t)((code << 1) | (codes_in[i * 6 + b] ? 1 : 0));
        uint8_t nb = rev[code & 0x3F];
        nibbles_out[i] = (nb != 0xFF) ? nb : 0;
    }
}

void vlc_8b10b_encode(const uint8_t *bytes_in, int n_bytes,
                       uint8_t *codes_out, int *running_disparity)
{
    if (!bytes_in || !codes_out || n_bytes <= 0) return;
    int rd = running_disparity ? *running_disparity : -1;
    for (int i = 0; i < n_bytes; i++) {
        uint8_t byte = bytes_in[i];
        int ones = 0;
        for (int b = 0; b < 8; b++) if ((byte >> b) & 1) ones++;
        /* Complement if more than 4 ones, to reduce DC imbalance */
        int complemented = (ones > 4);
        uint8_t code = complemented ? (uint8_t)(byte ^ 0xFF) : byte;
        /* Header: bit9 = complement flag, bit8 = running disparity sign */
        uint16_t out10;
        int hdr_bit9 = complemented ? 1 : 0;
        int hdr_bit8 = (rd > 0) ? 1 : 0;
        out10 = (uint16_t)((hdr_bit9 << 9) | (hdr_bit8 << 8) | code);
        for (int b = 0; b < 10; b++)
            codes_out[i * 10 + b] = (uint8_t)((out10 >> (9 - b)) & 1u);
        /* Update running disparity */
        int co = 0;
        for (int b = 0; b < 8; b++) if ((code >> b) & 1) co++;
        rd += (co - (8 - co)) + (hdr_bit9 + hdr_bit8 - 1);
    }
    if (running_disparity) *running_disparity = rd;
}

void vlc_8b10b_decode(const uint8_t *codes_in, int n_codes,
                       uint8_t *bytes_out)
{
    if (!codes_in || !bytes_out || n_codes <= 0) return;
    int n_bytes = n_codes / 10;
    for (int i = 0; i < n_bytes; i++) {
        uint16_t in10 = 0;
        for (int b = 0; b < 10; b++)
            in10 = (uint16_t)((in10 << 1) | (codes_in[i * 10 + b] ? 1u : 0u));
        int complemented = (int)((in10 >> 9) & 1u);
        uint8_t cd  = (uint8_t)(in10 & 0xFFu);
        bytes_out[i] = complemented ? (uint8_t)(cd ^ 0xFFu) : cd;
    }
}

void vlc_pack_bits(const uint8_t *bits_in, int n_bits, uint8_t *bytes_out)
{
    if (!bits_in || !bytes_out || n_bits <= 0) return;
    int nb = (n_bits + 7) / 8;
    memset(bytes_out, 0, (size_t)nb);
    for (int i = 0; i < n_bits; i++)
        if (bits_in[i])
            bytes_out[i / 8] |= (uint8_t)(1u << (7u - (unsigned)(i % 8)));
}

void vlc_unpack_bits(const uint8_t *bytes_in, int n_bytes,
                      uint8_t *bits_out, int n_bits)
{
    if (!bytes_in || !bits_out || n_bytes <= 0 || n_bits <= 0) return;
    for (int i = 0; i < n_bits; i++) {
        int bi = i / 8, bp = 7 - (i % 8);
        bits_out[i] = (bi < n_bytes) ? (uint8_t)((bytes_in[bi] >> bp) & 1u) : 0;
    }
}

void vlc_prbs7_generate(uint8_t *seed, int n_bits, uint8_t *bits_out)
{
    if (!seed || !bits_out || n_bits <= 0) return;
    uint8_t reg = *seed & 0x7Fu;
    if (reg == 0) reg = 0x01u;
    for (int i = 0; i < n_bits; i++) {
        uint8_t fb = (uint8_t)(((reg >> 6) ^ (reg >> 5)) & 1u);
        bits_out[i] = reg & 1u;
        reg = (uint8_t)(((reg << 1) | fb) & 0x7Fu);
    }
    *seed = reg;
}

long vlc_count_bit_errors(const uint8_t *ref, const uint8_t *test, int n_bits)
{
    if (!ref || !test || n_bits <= 0) return 0;
    long errors = 0;
    for (int i = 0; i < n_bits; i++)
        if ((ref[i] & 1) != (test[i] & 1)) errors++;
    return errors;
}
