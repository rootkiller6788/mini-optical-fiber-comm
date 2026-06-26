/**
 * vlc_ofdm.c — Optical OFDM for VLC: DCO-OFDM, ACO-OFDM
 *
 * Implements DCO-OFDM and ACO-OFDM for intensity-modulated VLC.
 * IM/DD constraint requires real, non-negative signals → Hermitian symmetry.
 *
 * References:
 *   - Armstrong, "OFDM for Optical Communications", JLT 2009
 *   - Dissanayake & Armstrong, JLT 2013
 *   - IEEE 802.15.7-2018 Section 17 (OFDM PHY)
 *
 * Knowledge:
 *   L3: IFFT/FFT, Hermitian symmetry
 *   L5: DCO-OFDM and ACO-OFDM algorithms
 *   L6: Complete OFDM-VLC transceiver
 */

#include "vlc_ofdm.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include <complex.h>

/* ── OFDM Config Init ────────────────────────────────────────────── */

void vlc_ofdm_init(vlc_ofdm_config_t *ofdm, int n_subcarriers,
                    int cp_len, int mod_order, double bandwidth)
{
    if (!ofdm) return;
    memset(ofdm, 0, sizeof(*ofdm));
    ofdm->num_subcarriers   = n_subcarriers;
    ofdm->cp_length         = cp_len;
    ofdm->modulation_order  = mod_order;
    ofdm->sampling_rate     = bandwidth;
    ofdm->subcarrier_spacing = bandwidth / n_subcarriers;
    ofdm->hermite_symmetry  = 1;
    /* Data carriers: exclude DC (0), Nyquist (N/2), and guard bands */
    ofdm->num_data_carriers  = n_subcarriers / 2 - 2;
    ofdm->num_pilot_carriers = n_subcarriers / 16;
    ofdm->dc_bias            = 0.2;
    ofdm->clipping_level     = 1.0;
}

/* ── Subcarrier Mapping ────────────────────────────────────────────
 *
 * With Hermitian symmetry for real time-domain output:
 *   X[N-k] = conj(X[k]) for k = 1..N/2-1
 *   X[0] = X[N/2] = 0 (DC and Nyquist set to zero)
 *
 * For DCO-OFDM: all data subcarriers used (1..N/2-1).
 * For ACO-OFDM: only odd subcarriers carry data.
 */

void vlc_ofdm_map_subcarriers(const vlc_ofdm_config_t *ofdm,
                               const uint8_t *bits_in, int n_bits,
                               vlc_complex_t *freq_out)
{
    if (!ofdm || !bits_in || !freq_out || n_bits <= 0) return;

    int N = ofdm->num_subcarriers;
    int M = ofdm->modulation_order;
    int bits_per_sym = (int)log2((double)M);

    /* Zero all subcarriers */
    for (int k = 0; k < N; k++) freq_out[k] = 0.0 + 0.0*I;

    int bit_idx = 0;
    /* Map data to subcarriers 1..N/2-1 */
    for (int k = 1; k < N / 2 && bit_idx < n_bits; k++) {
        uint8_t bits[8] = {0};
        for (int b = 0; b < bits_per_sym && bit_idx < n_bits; b++)
            bits[b] = bits_in[bit_idx++];
        freq_out[k] = vlc_qam_map(bits, M);
        /* Hermitian symmetry: X[N-k] = conj(X[k]) */
        freq_out[N - k] = conj(freq_out[k]);
    }
}

/* ── IFFT ──────────────────────────────────────────────────────────
 *
 * Direct O(N^2) IFFT for clarity (FFT radix-2 would be used in practice).
 * x[n] = (1/N) * sum_{k=0}^{N-1} X[k] * exp(j*2*pi*k*n/N)
 *
 * For real output (Hermitian input), x[n] will be real-valued.
 */

void vlc_ofdm_ifft(int n_fft, const vlc_complex_t *freq_in, double *time_out)
{
    if (!freq_in || !time_out || n_fft <= 0) return;

    for (int n = 0; n < n_fft; n++) {
        vlc_complex_t sum = 0.0 + 0.0*I;
        for (int k = 0; k < n_fft; k++) {
            double theta = 2.0 * M_PI * k * n / (double)n_fft;
            sum += freq_in[k] * cexp(I * theta);
        }
        time_out[n] = creal(sum) / (double)n_fft;
    }
}

/* ── Cyclic Prefix ───────────────────────────────────────────────── */

void vlc_ofdm_add_cp(int n_fft, int cp_len,
                      const double *symbol_in, double *symbol_out)
{
    if (!symbol_in || !symbol_out || n_fft <= 0 || cp_len <= 0) return;
    /* Copy last cp_len samples to front */
    for (int i = 0; i < cp_len; i++)
        symbol_out[i] = symbol_in[n_fft - cp_len + i];
    /* Copy full symbol */
    for (int i = 0; i < n_fft; i++)
        symbol_out[cp_len + i] = symbol_in[i];
}

void vlc_ofdm_remove_cp(int n_fft, int cp_len,
                         const double *symbol_in, double *symbol_out)
{
    if (!symbol_in || !symbol_out || n_fft <= 0 || cp_len <= 0) return;
    for (int i = 0; i < n_fft; i++)
        symbol_out[i] = symbol_in[cp_len + i];
}

/* ── FFT (Demodulation) ────────────────────────────────────────────
 *
 * X[k] = sum_{n=0}^{N-1} x[n] * exp(-j*2*pi*k*n/N)
 */

void vlc_ofdm_fft(int n_fft, const double *time_in, vlc_complex_t *freq_out)
{
    if (!time_in || !freq_out || n_fft <= 0) return;

    for (int k = 0; k < n_fft; k++) {
        vlc_complex_t sum = 0.0 + 0.0*I;
        for (int n = 0; n < n_fft; n++) {
            double theta = -2.0 * M_PI * k * n / (double)n_fft;
            sum += time_in[n] * cexp(I * theta);
        }
        freq_out[k] = sum;
    }
}

/* ── Subcarrier Demapping ────────────────────────────────────────── */

void vlc_ofdm_demap_subcarriers(const vlc_ofdm_config_t *ofdm,
                                 const vlc_complex_t *freq_in,
                                 uint8_t *bits_out, int n_bits)
{
    if (!ofdm || !freq_in || !bits_out || n_bits <= 0) return;

    int N = ofdm->num_subcarriers;
    int M = ofdm->modulation_order;
    int bits_per_sym = (int)log2((double)M);

    int bit_idx = 0;
    for (int k = 1; k < N / 2 && bit_idx < n_bits; k++) {
        vlc_complex_t sym = freq_in[k];
        uint8_t bits[8] = {0};
        vlc_qam_demap(sym, M, bits);
        for (int b = 0; b < bits_per_sym && bit_idx < n_bits; b++)
            bits_out[bit_idx++] = bits[b];
    }
}

/* ── DCO-OFDM ──────────────────────────────────────────────────────
 *
 * DCO-OFDM: Add DC bias B_DC + hard-clip negative values to 0.
 * B_DC = mu * sigma_x where mu ~2.24 for ~0.1% clipping probability.
 * Pros: simple, uses all subcarriers.
 * Cons: DC bias wastes optical power, clipping distortion.
 */

double vlc_dco_ofdm_bias_clip(double *samples, int n_samples,
                               double dc_bias, double clip_high)
{
    if (!samples || n_samples <= 0) return 0.0;
    double clip_power = 0.0;

    for (int i = 0; i < n_samples; i++) {
        double val = samples[i] + dc_bias;
        if (val < 0.0) {
            clip_power += val * val;
            val = 0.0;
        }
        if (clip_high > 0.0 && val > clip_high) {
            clip_power += (val - clip_high) * (val - clip_high);
            val = clip_high;
        }
        samples[i] = val;
    }
    return clip_power;
}

void vlc_dco_ofdm_modulate(const vlc_ofdm_config_t *ofdm,
                            const uint8_t *bits_in, int n_bits,
                            double *signal_out, int *n_symbols)
{
    if (!ofdm || !bits_in || !signal_out || !n_symbols) return;

    int N     = ofdm->num_subcarriers;
    int cp    = ofdm->cp_length;
    int M     = ofdm->modulation_order;
    int bps   = (int)log2((double)M);
    int bits_per_sym = ofdm->num_data_carriers * bps;

    if (n_bits < bits_per_sym) {
        *n_symbols = 0;
        return;
    }

    int nsym = n_bits / bits_per_sym;
    *n_symbols = nsym;

    vlc_complex_t *freq = (vlc_complex_t *)calloc((size_t)N, sizeof(vlc_complex_t));
    double        *time_sym = (double *)calloc((size_t)(N + cp), sizeof(double));
    if (!freq || !time_sym) { free(freq); free(time_sym); *n_symbols = 0; return; }

    for (int s = 0; s < nsym; s++) {
        vlc_ofdm_map_subcarriers(ofdm, bits_in + s * bits_per_sym, bits_per_sym, freq);
        vlc_ofdm_ifft(N, freq, time_sym + cp);
        vlc_dco_ofdm_bias_clip(time_sym + cp, N, ofdm->dc_bias, ofdm->clipping_level);
        vlc_ofdm_add_cp(N, cp, time_sym + cp, time_sym);
        memcpy(signal_out + s * (N + cp), time_sym, (size_t)(N + cp) * sizeof(double));
    }

    free(freq);
    free(time_sym);
}

void vlc_dco_ofdm_demodulate(const vlc_ofdm_config_t *ofdm,
                              const double *signal_in, int n_samples,
                              uint8_t *bits_out, int *n_bits)
{
    if (!ofdm || !signal_in || !bits_out || !n_bits) return;

    int N   = ofdm->num_subcarriers;
    int cp  = ofdm->cp_length;
    int M   = ofdm->modulation_order;
    int bps = (int)log2((double)M);
    int sym_len = N + cp;
    int nsym = n_samples / sym_len;
    int bits_per_sym = ofdm->num_data_carriers * bps;

    vlc_complex_t *freq = (vlc_complex_t *)calloc((size_t)N, sizeof(vlc_complex_t));
    double        *time_sym = (double *)calloc((size_t)N, sizeof(double));
    if (!freq || !time_sym) { free(freq); free(time_sym); *n_bits = 0; return; }

    for (int s = 0; s < nsym; s++) {
        vlc_ofdm_remove_cp(N, cp, signal_in + s * sym_len, time_sym);
        /* Remove DC bias estimate (simple average) */
        double dc_est = 0.0;
        for (int i = 0; i < N; i++) dc_est += time_sym[i];
        dc_est /= N;
        for (int i = 0; i < N; i++) time_sym[i] -= dc_est;
        vlc_ofdm_fft(N, time_sym, freq);
        vlc_ofdm_demap_subcarriers(ofdm, freq, bits_out + s * bits_per_sym, bits_per_sym);
    }

    *n_bits = nsym * bits_per_sym;
    free(freq);
    free(time_sym);
}

/* ── ACO-OFDM ──────────────────────────────────────────────────────
 *
 * ACO-OFDM: Only odd subcarriers carry data. Even subcarriers = 0.
 * Clipping at zero: all negative values → 0 (no DC bias needed).
 * Clipping noise falls on even subcarriers → does not corrupt data.
 *
 * Pros: power-efficient (no DC bias), clipping noise orthogonal to data.
 * Cons: half the spectral efficiency of DCO-OFDM for same constellation.
 */

double vlc_aco_ofdm_clip(double *samples, int n_samples)
{
    if (!samples || n_samples <= 0) return 0.0;
    double clip_power = 0.0;
    for (int i = 0; i < n_samples; i++) {
        if (samples[i] < 0.0) {
            clip_power += samples[i] * samples[i];
            samples[i] = 0.0;
        }
    }
    return clip_power;
}

void vlc_aco_ofdm_map(const vlc_ofdm_config_t *ofdm,
                       const uint8_t *bits_in, int n_bits,
                       vlc_complex_t *freq_out)
{
    if (!ofdm || !bits_in || !freq_out || n_bits <= 0) return;

    int N = ofdm->num_subcarriers;
    int M = ofdm->modulation_order;
    int bps = (int)log2((double)M);

    for (int k = 0; k < N; k++) freq_out[k] = 0.0 + 0.0*I;

    int bit_idx = 0;
    /* ACO: only odd subcarriers (1, 3, 5, ..., N/2-1) */
    for (int k = 1; k < N / 2; k += 2) {
        if (bit_idx >= n_bits) break;
        uint8_t bits[8] = {0};
        for (int b = 0; b < bps && bit_idx < n_bits; b++)
            bits[b] = bits_in[bit_idx++];
        freq_out[k] = vlc_qam_map(bits, M);
        freq_out[N - k] = conj(freq_out[k]);
    }
}

void vlc_aco_ofdm_modulate(const vlc_ofdm_config_t *ofdm,
                            const uint8_t *bits_in, int n_bits,
                            double *signal_out, int *n_symbols)
{
    if (!ofdm || !bits_in || !signal_out || !n_symbols) return;

    int N   = ofdm->num_subcarriers;
    int cp  = ofdm->cp_length;
    int M   = ofdm->modulation_order;
    int bps = (int)log2((double)M);
    /* ACO: odd subcarriers only → N/4 data carriers per symbol */
    int data_per_sym = (N / 4) * bps;
    int bits_per_sym = data_per_sym;

    if (n_bits < bits_per_sym) { *n_symbols = 0; return; }

    int nsym = n_bits / bits_per_sym;
    *n_symbols = nsym;

    vlc_complex_t *freq = (vlc_complex_t *)calloc((size_t)N, sizeof(vlc_complex_t));
    double        *time_sym = (double *)calloc((size_t)(N + cp), sizeof(double));
    if (!freq || !time_sym) { free(freq); free(time_sym); *n_symbols = 0; return; }

    for (int s = 0; s < nsym; s++) {
        vlc_aco_ofdm_map(ofdm, bits_in + s * bits_per_sym, bits_per_sym, freq);
        vlc_ofdm_ifft(N, freq, time_sym + cp);
        vlc_aco_ofdm_clip(time_sym + cp, N);
        vlc_ofdm_add_cp(N, cp, time_sym + cp, time_sym);
        memcpy(signal_out + s * (N + cp), time_sym, (size_t)(N + cp) * sizeof(double));
    }

    free(freq);
    free(time_sym);
}

void vlc_aco_ofdm_demodulate(const vlc_ofdm_config_t *ofdm,
                              const double *signal_in, int n_samples,
                              uint8_t *bits_out, int *n_bits)
{
    if (!ofdm || !signal_in || !bits_out || !n_bits) return;

    int N   = ofdm->num_subcarriers;
    int cp  = ofdm->cp_length;
    int M   = ofdm->modulation_order;
    int bps = (int)log2((double)M);
    int sym_len = N + cp;
    int nsym = n_samples / sym_len;
    int bits_per_sym = (N / 4) * bps;

    vlc_complex_t *freq = (vlc_complex_t *)calloc((size_t)N, sizeof(vlc_complex_t));
    double        *time_sym = (double *)calloc((size_t)N, sizeof(double));
    if (!freq || !time_sym) { free(freq); free(time_sym); *n_bits = 0; return; }

    for (int s = 0; s < nsym; s++) {
        vlc_ofdm_remove_cp(N, cp, signal_in + s * sym_len, time_sym);
        vlc_ofdm_fft(N, time_sym, freq);
        /* ACO: extract from odd subcarriers only */
        int bit_idx = s * bits_per_sym;
        for (int k = 1; k < N / 2; k += 2) {
            if (bit_idx >= s * bits_per_sym + bits_per_sym) break;
            uint8_t bits[8] = {0};
            vlc_qam_demap(freq[k], M, bits);
            for (int b = 0; b < bps; b++)
                bits_out[bit_idx++] = bits[b];
        }
    }

    *n_bits = nsym * bits_per_sym;
    free(freq);
    free(time_sym);
}

/* ── QAM Mapping ───────────────────────────────────────────────────
 *
 * Gray-coded square M-QAM: M ∈ {4, 16, 64}.
 * Normalized to unit average power.
 */

vlc_complex_t vlc_qam_map(const uint8_t *bits, int M)
{
    int bps = (int)log2((double)M);
    int L   = 1 << (bps / 2);  /* sqrt(M) */

    /* Extract I and Q bit groups */
    int i_val = 0, q_val = 0;
    for (int b = 0; b < bps / 2; b++) {
        i_val = (i_val << 1) | (bits[b] ? 1 : 0);
        q_val = (q_val << 1) | (bits[bps / 2 + b] ? 1 : 0);
    }

    /* Gray code to linear: g → (2g - (L-1)) */
    int i_gray = i_val ^ (i_val >> 1);
    int q_gray = q_val ^ (q_val >> 1);

    /* Convert to constellation coordinate (avoid 'I' name = complex.h macro) */
    double I_val = (2.0 * i_gray - (L - 1));
    double Q_val = (2.0 * q_gray - (L - 1));

    /* Normalize to unit average power */
    double norm = sqrt((L * L - 1.0) / 6.0);
    if (norm <= 0.0) norm = 1.0;

    return (I_val / norm) + (Q_val / norm) * _Complex_I;
}

void vlc_qam_demap(vlc_complex_t symbol, int M, uint8_t *bits_out)
{
    int bps = (int)log2((double)M);
    int L   = 1 << (bps / 2);

    double norm = sqrt((L * L - 1.0) / 6.0);
    if (norm <= 0.0) norm = 1.0;

    double I_scaled = creal(symbol) * norm;
    double Q_scaled = cimag(symbol) * norm;

    /* Hard decision to nearest constellation point */
    int i_dec = (int)round((I_scaled + (L - 1)) / 2.0);
    int q_dec = (int)round((Q_scaled + (L - 1)) / 2.0);
    if (i_dec < 0) i_dec = 0;
    if (i_dec >= L) i_dec = L - 1;
    if (q_dec < 0) q_dec = 0;
    if (q_dec >= L) q_dec = L - 1;

    /* Gray decode: iterative approach.
     * gray_to_bin: for (mask = gray>>1; mask; mask>>=1) val ^= mask; */
    int i_bin = i_dec;
    int q_bin = q_dec;
    for (int mask = i_bin >> 1; mask != 0; mask >>= 1) i_bin ^= mask;
    for (int mask = q_bin >> 1; mask != 0; mask >>= 1) q_bin ^= mask;

    for (int b = 0; b < bps / 2; b++) {
        bits_out[b]             = (uint8_t)((i_bin >> (bps/2 - 1 - b)) & 1);
        bits_out[bps / 2 + b]   = (uint8_t)((q_bin >> (bps/2 - 1 - b)) & 1);
    }
}

double vlc_evm(const vlc_complex_t *ref, const vlc_complex_t *rx, int n_symbols)
{
    if (!ref || !rx || n_symbols <= 0) return 0.0;
    double num = 0.0, den = 0.0;
    for (int i = 0; i < n_symbols; i++) {
        double err_re = creal(ref[i]) - creal(rx[i]);
        double err_im = cimag(ref[i]) - cimag(rx[i]);
        num += err_re * err_re + err_im * err_im;
        den += creal(ref[i]) * creal(ref[i]) + cimag(ref[i]) * cimag(ref[i]);
    }
    if (den <= 0.0) return 0.0;
    return sqrt(num / den) * 100.0;
}

double vlc_evm_to_snr(double evm_percent)
{
    if (evm_percent <= 0.0) return 200.0;
    return -20.0 * log10(evm_percent / 100.0);
}
