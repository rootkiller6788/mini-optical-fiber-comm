/**
 * fiber_modulation.c — Optical Modulation & Detection Implementation
 *
 * Implements generation, pulse shaping, and coherent detection for
 * optical modulation formats:
 *   - IM-DD: OOK-NRZ, OOK-RZ
 *   - Coherent: BPSK, QPSK, M-QAM, DP-QPSK
 *   - OFDM (baseline)
 *
 * Includes:
 *   - Raised-cosine / root-raised-cosine pulse shaping
 *   - Constellation mapping with Gray coding
 *   - Carrier phase recovery (Viterbi-Viterbi, Blind Phase Search)
 *   - Adaptive equalization (DD-LMS)
 *   - EVM computation
 *
 * Reference: Agrawal "Fiber-Optic Communication Systems" (5th Ed, 2021), Ch. 8
 *            Kikuchi, "Fundamentals of Coherent Optical Fiber Communications"
 *              IEEE JLT, Vol. 34, No. 1, 2016
 *            Savory, "Digital Coherent Optical Receivers: Algorithms and
 *              Subsystems", IEEE JSTQE, 2010
 *
 * L1: Modulation format definitions, constellation parameters
 * L2: IQ modulation principle, pulse shaping, coherent detection
 * L5: RRC filter design, Viterbi-Viterbi phase estimation, DD-LMS
 * L6: IM-DD OOK, coherent QPSK, DP-M-QAM waveform generation
 */

#include "../include/fiber_modulation.h"
#include "../include/fiber_system.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ---- Modulation Spec --------------------------------------------------- */

const char *modulation_format_name(ModulationFormat fmt)
{
    switch (fmt) {
        case MOD_OOK_NRZ:   return "OOK-NRZ";
        case MOD_OOK_RZ:    return "OOK-RZ";
        case MOD_BPSK:      return "BPSK";
        case MOD_QPSK:      return "QPSK";
        case MOD_16QAM:     return "16QAM";
        case MOD_64QAM:     return "64QAM";
        case MOD_DP_QPSK:   return "DP-QPSK";
        case MOD_DP_16QAM:  return "DP-16QAM";
        case MOD_PAM4:      return "PAM4";
        case MOD_OFDM:      return "OFDM";
        default:            return "Unknown";
    }
}

double spectral_efficiency(ModulationFormat fmt)
{
    switch (fmt) {
        case MOD_OOK_NRZ:
        case MOD_OOK_RZ:    return 1.0;
        case MOD_BPSK:      return 1.0;
        case MOD_QPSK:      return 2.0;
        case MOD_16QAM:     return 4.0;
        case MOD_64QAM:     return 6.0;
        case MOD_DP_QPSK:   return 4.0;  /* 2 pol × 2 bits/sym */
        case MOD_DP_16QAM:  return 8.0;  /* 2 pol × 4 bits/sym */
        case MOD_PAM4:      return 2.0;
        case MOD_OFDM:      return 4.0;
        default:            return 0.0;
    }
}

double shannon_limit_eb_n0_db(double spectral_efficiency_bps_per_Hz)
{
    /* Shannon limit: C/B = log2(1 + SNR)
     * η = C/B
     * SNR = 2^η - 1
     * Eb/N0 = SNR/η
     * Eb/N0_dB = 10·log10( (2^η - 1) / η )
     */
    if (spectral_efficiency_bps_per_Hz < 1e-9) return -1.59;  /* Infinite bandwidth limit */
    double snr = pow(2.0, spectral_efficiency_bps_per_Hz) - 1.0;
    double eb_n0 = snr / spectral_efficiency_bps_per_Hz;
    return 10.0 * log10(eb_n0);
}

ModulationSpec *modulation_spec_create(ModulationFormat fmt)
{
    ModulationSpec *spec = (ModulationSpec*)calloc(1, sizeof(ModulationSpec));
    if (!spec) return NULL;
    spec->format = fmt;

    switch (fmt) {
        case MOD_QPSK:
            spec->M = 4;
            spec->bits_per_symbol = 2;
            break;
        case MOD_16QAM:
            spec->M = 16;
            spec->bits_per_symbol = 4;
            break;
        case MOD_64QAM:
            spec->M = 64;
            spec->bits_per_symbol = 6;
            break;
        case MOD_OOK_NRZ:
        case MOD_OOK_RZ:
        case MOD_BPSK:
            spec->M = 2;
            spec->bits_per_symbol = 1;
            break;
        case MOD_DP_QPSK:
            spec->M = 4;
            spec->bits_per_symbol = 4;  /* 2 pol × 2 bits */
            break;
        case MOD_DP_16QAM:
            spec->M = 16;
            spec->bits_per_symbol = 8;  /* 2 pol × 4 bits */
            break;
        case MOD_PAM4:
            spec->M = 4;
            spec->bits_per_symbol = 2;
            break;
        case MOD_OFDM:
            spec->M = 4;
            spec->bits_per_symbol = 4;
            break;
        default:
            spec->M = 2;
            spec->bits_per_symbol = 1;
    }
    return spec;
}

void modulation_spec_free(ModulationSpec *spec)
{
    if (!spec) return;
    if (spec->constellation) free(spec->constellation);
    free(spec);
}

/* ---- Constellation Generation ------------------------------------------ */

int constellation_generate(ModulationSpec *spec)
{
    if (!spec) return -1;

    int M = spec->M;
    spec->constellation = (ConstellationPoint*)calloc((size_t)M,
                                                       sizeof(ConstellationPoint));
    if (!spec->constellation) return -1;
    spec->const_size = M;

    if (M == 2) {
        /* BPSK: points at ±1 on I axis */
        spec->constellation[0].in_phase = 1.0;  spec->constellation[0].quadrature = 0.0;
        spec->constellation[0].bits = 0;
        spec->constellation[1].in_phase = -1.0; spec->constellation[1].quadrature = 0.0;
        spec->constellation[1].bits = 1;
    } else if (M == 4) {
        /* QPSK: points at (±1±j)/√2 */
        double a = 1.0 / sqrt(2.0);
        /* Gray code: 00 → +1+j, 01 → -1+j, 11 → -1-j, 10 → +1-j */
        spec->constellation[0].in_phase = a;   spec->constellation[0].quadrature = a;
        spec->constellation[0].bits = 0;
        spec->constellation[1].in_phase = -a;  spec->constellation[1].quadrature = a;
        spec->constellation[1].bits = 1;
        spec->constellation[2].in_phase = -a;  spec->constellation[2].quadrature = -a;
        spec->constellation[2].bits = 3;
        spec->constellation[3].in_phase = a;   spec->constellation[3].quadrature = -a;
        spec->constellation[3].bits = 2;
    } else if (M == 16) {
        /* 16QAM with Gray coding */
        int sqrtM = 4;
        double d = 1.0 / sqrt(10.0);  /* Normalize to unit avg energy */
        for (int i = 0; i < sqrtM; i++) {
            for (int q = 0; q < sqrtM; q++) {
                int idx = i * sqrtM + q;
                spec->constellation[idx].in_phase = (2.0 * (double)i - (double)(sqrtM - 1)) * d;
                spec->constellation[idx].quadrature = (2.0 * (double)q - (double)(sqrtM - 1)) * d;
                /* Gray encode I and Q independently */
                int i_gray = i ^ (i >> 1);
                int q_gray = q ^ (q >> 1);
                spec->constellation[idx].bits = (uint8_t)((i_gray << 2) | q_gray);
            }
        }
    } else if (M == 64) {
        int sqrtM = 8;
        double d = 1.0 / sqrt(42.0);
        for (int i = 0; i < sqrtM; i++) {
            for (int q = 0; q < sqrtM; q++) {
                int idx = i * sqrtM + q;
                spec->constellation[idx].in_phase = (2.0 * (double)i - (double)(sqrtM - 1)) * d;
                spec->constellation[idx].quadrature = (2.0 * (double)q - (double)(sqrtM - 1)) * d;
                int i_gray = i ^ (i >> 1);
                int q_gray = q ^ (q >> 1);
                spec->constellation[idx].bits = (uint8_t)((i_gray << 3) | q_gray);
            }
        }
    }

    constellation_normalize(spec);
    spec->E_s = constellation_avg_energy(spec);
    spec->E_b = spec->E_s / (double)spec->bits_per_symbol;

    return 0;
}

double constellation_d_min(const ModulationSpec *spec)
{
    if (!spec || !spec->constellation || spec->const_size < 2)
        return 0.0;

    double d_min = 1e30;
    for (int i = 0; i < spec->const_size; i++) {
        for (int j = i + 1; j < spec->const_size; j++) {
            double di = spec->constellation[i].in_phase - spec->constellation[j].in_phase;
            double dq = spec->constellation[i].quadrature - spec->constellation[j].quadrature;
            double d = di * di + dq * dq;
            if (d < d_min) d_min = d;
        }
    }
    return sqrt(d_min);
}

double constellation_avg_energy(const ModulationSpec *spec)
{
    if (!spec || !spec->constellation || spec->const_size == 0)
        return 0.0;

    double sum = 0.0;
    for (int i = 0; i < spec->const_size; i++) {
        sum += spec->constellation[i].in_phase * spec->constellation[i].in_phase
             + spec->constellation[i].quadrature * spec->constellation[i].quadrature;
    }
    return sum / (double)spec->const_size;
}

void constellation_normalize(ModulationSpec *spec)
{
    double E_avg = constellation_avg_energy(spec);
    if (E_avg < 1e-20) return;
    double scale = 1.0 / sqrt(E_avg);
    for (int i = 0; i < spec->const_size; i++) {
        spec->constellation[i].in_phase *= scale;
        spec->constellation[i].quadrature *= scale;
    }
}

uint8_t qam_gray_encode(int index, int M)
{
    /* Standard binary reflected Gray code */
    (void)M;
    return (uint8_t)(index ^ (index >> 1));
}

void qam_gray_decode(uint8_t encoded, int M, int *bits, int nbits)
{
    /* Inverse Gray code: index = decode_gray(gray_code) */
    (void)M;
    int idx = (int)encoded;
    int mask = idx >> 1;
    while (mask) { idx ^= mask; mask >>= 1; }
    for (int b = 0; b < nbits; b++) {
        bits[b] = (idx >> b) & 1;
    }
}

/* ---- Pulse Shaping ------------------------------------------------------ */

double raised_cosine_pulse(double t, double T_symbol, double alpha)
{
    if (fabs(T_symbol) < 1e-20) return 0.0;

    double t_T = t / T_symbol;
    double t_alpha_T = 2.0 * alpha * t_T;

    if (fabs(t_T) < 1e-12)
        return 1.0 / T_symbol;

    /* Zero crossings at t = ±T_symbol/(2α) */
    if (fabs(t_alpha_T - 1.0) < 1e-12 || fabs(t_alpha_T + 1.0) < 1e-12)
        return (M_PI / 4.0) * sin(M_PI * t_T) / (M_PI * t_T) / T_symbol;

    double sinc_val = sin(M_PI * t_T) / (M_PI * t_T);
    double cos_val  = cos(M_PI * alpha * t_T);
    double denom    = 1.0 - t_alpha_T * t_alpha_T;

    return sinc_val * cos_val / denom / T_symbol;
}

double root_raised_cosine_pulse(double t, double T_symbol, double alpha)
{
    if (fabs(T_symbol) < 1e-20) return 0.0;

    double t_T = t / T_symbol;
    double a = alpha;

    /* Special cases */
    if (fabs(t_T) < 1e-12)
        return (1.0 - a + 4.0 * a / M_PI) / sqrt(T_symbol);

    if (fabs(fabs(t_T) - 1.0 / (4.0 * a)) < 1e-12) {
        double s = a / sqrt(2.0 * T_symbol);
        double t1 = (1.0 + 2.0 / M_PI) * sin(M_PI / (4.0 * a));
        double t2 = (1.0 - 2.0 / M_PI) * cos(M_PI / (4.0 * a));
        return s * (t1 + t2);
    }

    double pi_t = M_PI * t_T;
    double a_pi_t = 4.0 * a * t_T;

    double num = sin(pi_t * (1.0 - a)) + 4.0 * a * t_T * cos(pi_t * (1.0 + a));
    double denom = pi_t * (1.0 - a_pi_t * a_pi_t);

    return (num / denom) / sqrt(T_symbol);
}

void rrc_filter_taps(double *taps, int span, int N_sps,
                      double T_symbol, double alpha)
{
    int N_taps = 2 * span * N_sps + 1;
    int center = span * N_sps;

    for (int i = 0; i < N_taps; i++) {
        double t = ((double)(i - center) / (double)N_sps) * T_symbol;
        taps[i] = root_raised_cosine_pulse(t, T_symbol, alpha);
    }

    /* Normalize to unit energy */
    double energy = 0.0;
    for (int i = 0; i < N_taps; i++)
        energy += taps[i] * taps[i];
    if (energy > 1e-20) {
        double norm = 1.0 / sqrt(energy);
        for (int i = 0; i < N_taps; i++)
            taps[i] *= norm;
    }
}

int pulse_shape(const SymbolStream *sym, const double *rrc_taps,
                 int N_taps, int N_sps, ComplexField *waveform)
{
    if (!sym || !rrc_taps || !waveform || N_taps <= 0 || N_sps <= 0)
        return -1;

    int N_out = sym->N_sym * N_sps + N_taps - 1;

    /* Convolution: y[n] = Σ x[k]·h[n - k] */
    for (int n = 0; n < N_out; n++) {
        ComplexField sum = 0.0 + 0.0 * I;
        for (int k = 0; k < sym->N_sym; k++) {
            int idx = n - k * N_sps;
            if (idx >= 0 && idx < N_taps) {
                sum += sym->symbols[k].value * rrc_taps[idx];
            }
        }
        waveform[n] = sum;
    }

    return N_out;
}

int matched_filter(const ComplexField *waveform, int N_waveform,
                    const double *rrc_taps, int N_taps,
                    int N_sps, ComplexField *symbols_out,
                    int *N_syms_out)
{
    if (!waveform || !rrc_taps || !symbols_out || N_waveform <= 0)
        return -1;

    /* Matched filter: convolution with time-reversed RRC */
    int N_syms = (N_waveform - N_taps) / N_sps + 1;
    if (N_syms <= 0) return -1;

    for (int k = 0; k < N_syms; k++) {
        ComplexField sum = 0.0 + 0.0 * I;
        int n0 = k * N_sps;
        for (int i = 0; i < N_taps; i++) {
            int idx = n0 + N_taps - 1 - i;
            if (idx >= 0 && idx < N_waveform) {
                sum += waveform[idx] * rrc_taps[i];
            }
        }
        symbols_out[k] = sum;
    }

    if (N_syms_out) *N_syms_out = N_syms;
    return 0;
}

/* ---- OOK Generation ---------------------------------------------------- */

int ook_nrz_generate(OpticalSignal *sig, const uint8_t *bits, int N_bits,
                      double bit_rate_Gbps, double extinction_ratio_dB,
                      double rise_time_fraction)
{
    if (!sig || !bits || N_bits <= 0) return -1;

    double T_bit = 1.0 / bit_rate_Gbps;  /* ps */
    int N = sig->N;

    /* Calculate samples per bit */
    int samples_per_bit = (int)(T_bit / sig->dt);
    if (samples_per_bit < 2) samples_per_bit = 2;

    /* ER_linear = P1/P0 */
    double ER_lin = pow(10.0, extinction_ratio_dB / 10.0);
    double P1 = 1.0;
    double P0 = P1 / ER_lin;

    double amp1 = sqrt(P1);
    double amp0 = sqrt(P0);

    /* Rise time in ps */
    double rise_time = T_bit * rise_time_fraction;
    if (rise_time < sig->dt) rise_time = sig->dt;

    for (int i = 0; i < N; i++) {
        double t = ((double)i - (double)N / 2.0) * sig->dt;
        int bit_idx = (int)floor((t + (double)N*sig->dt/2.0) / T_bit);
        if (bit_idx < 0) bit_idx = 0;
        if (bit_idx >= N_bits) bit_idx = N_bits - 1;

        /* Find position within current bit */
        double t_in_bit = fmod(t + (double)N*sig->dt/2.0, T_bit);
        if (t_in_bit < 0.0) t_in_bit += T_bit;

        double amp;
        if (bits[bit_idx]) {
            amp = amp1;
        } else {
            amp = amp0;
        }

        /* Smooth transitions with raised cosine edge */
        if (bit_idx > 0) {
            int prev_bit = bits[bit_idx - 1];
            if (prev_bit != bits[bit_idx]) {
                if (t_in_bit < rise_time) {
                    double frac = 0.5 * (1.0 - cos(M_PI * t_in_bit / rise_time));
                    double amp_prev = prev_bit ? amp1 : amp0;
                    amp = frac * amp + (1.0 - frac) * amp_prev;
                }
            }
        }

        /* Similar for next bit boundary */
        if (bit_idx < N_bits - 1) {
            int next_bit = bits[bit_idx + 1];
            if (bits[bit_idx] != next_bit) {
                double t_to_end = T_bit - t_in_bit;
                if (t_to_end < rise_time) {
                    double frac = 0.5 * (1.0 - cos(M_PI * t_to_end / rise_time));
                    double amp_next = next_bit ? amp1 : amp0;
                    amp = frac * amp + (1.0 - frac) * amp_next;
                }
            }
        }

        sig->samples[i] = amp;
    }

    return 0;
}

int ook_rz_generate(OpticalSignal *sig, const uint8_t *bits, int N_bits,
                     double bit_rate_Gbps, double extinction_ratio_dB)
{
    if (!sig || !bits || N_bits <= 0) return -1;

    double T_bit = 1.0 / bit_rate_Gbps;
    /* OOK-RZ: 50% duty cycle */
    double ER_lin = pow(10.0, extinction_ratio_dB / 10.0);
    double amp1 = 1.0;

    int N = sig->N;

    for (int i = 0; i < N; i++) {
        double t = ((double)i - (double)N / 2.0) * sig->dt;
        int bit_idx = (int)floor((t + (double)N*sig->dt/2.0) / T_bit);
        if (bit_idx < 0) bit_idx = 0;
        if (bit_idx >= N_bits) bit_idx = N_bits - 1;

        double t_in_bit = fmod(t + (double)N*sig->dt/2.0, T_bit);
        if (t_in_bit < 0.0) t_in_bit += T_bit;

        if (bits[bit_idx] && t_in_bit < T_bit / 2.0) {
            sig->samples[i] = amp1;
        } else {
            sig->samples[i] = amp1 / sqrt(ER_lin);
        }
    }

    return 0;
}

/* ---- Coherent Signal Generation ---------------------------------------- */

int qpsk_generate(OpticalSignal *sig, const uint8_t *bits, int N_bits,
                   double symbol_rate_GBd, const double *rrc_taps,
                   int N_taps, int N_sps)
{
    if (!sig || !bits || N_bits < 2) return -1;
    (void)rrc_taps; (void)N_taps;

    /* QPSK: 2 bits/symbol */
    int N_symbols = N_bits / 2;
    double T_sym = 1.0 / symbol_rate_GBd;  /* ps */
    double a = 1.0 / sqrt(2.0);  /* Constellation amplitude */

    for (int i = 0; i < sig->N; i++) {
        double t = ((double)i - (double)sig->N / 2.0) * sig->dt;
        int sym_idx = (int)floor((t + (double)sig->N*sig->dt/2.0) / T_sym);
        if (sym_idx < 0) sym_idx = 0;
        if (sym_idx >= N_symbols) sym_idx = N_symbols - 1;

        int b_I = bits[2 * sym_idx];
        int b_Q = bits[2 * sym_idx + 1];

        double I_val = b_I ? -a : a;
        double Q_val = b_Q ? -a : a;

        sig->samples[i] = I_val + I * Q_val;
    }

    return 0;
}

int mqam_generate(OpticalSignal *sig, const uint8_t *bits, int N_bits,
                   int M, double symbol_rate_GBd,
                   const double *rrc_taps, int N_taps, int N_sps)
{
    if (!sig || !bits || N_bits < 1) return -1;
    (void)rrc_taps; (void)N_taps; (void)N_sps;

    int bits_per_sym = (int)log2((double)M);
    int N_symbols = N_bits / bits_per_sym;
    double T_sym = 1.0 / symbol_rate_GBd;

    /* Generate temporary spec for constellation lookup */
    ModulationSpec *spec = modulation_spec_create(M == 16 ? MOD_16QAM : MOD_QPSK);
    if (!spec) return -1;
    spec->M = M;
    spec->bits_per_symbol = bits_per_sym;
    constellation_generate(spec);

    int sqrtM = (int)sqrt((double)M);
    double d = 1.0 / sqrt(2.0 * (double)(M - 1) / 3.0);

    for (int i = 0; i < sig->N; i++) {
        double t = ((double)i - (double)sig->N / 2.0) * sig->dt;
        int sym_idx = (int)floor((t + (double)sig->N*sig->dt/2.0) / T_sym);
        if (sym_idx < 0) sym_idx = 0;
        if (sym_idx >= N_symbols) sym_idx = N_symbols - 1;

        /* Extract bits for this symbol */
        int I_bits = 0, Q_bits = 0;
        int half = bits_per_sym / 2;
        for (int b = 0; b < half; b++) {
            int bit_idx = sym_idx * bits_per_sym + b;
            if (bit_idx < N_bits) I_bits = (I_bits << 1) | bits[bit_idx];
        }
        for (int b = 0; b < half; b++) {
            int bit_idx = sym_idx * bits_per_sym + half + b;
            if (bit_idx < N_bits) Q_bits = (Q_bits << 1) | bits[bit_idx];
        }

        /* Gray decode to coordinates */
        int i_idx = I_bits ^ (I_bits >> 1);
        int q_idx = Q_bits ^ (Q_bits >> 1);

        double I_val = (2.0 * (double)i_idx - (double)(sqrtM - 1)) * d;
        double Q_val = (2.0 * (double)q_idx - (double)(sqrtM - 1)) * d;

        sig->samples[i] = I_val + I * Q_val;
    }

    modulation_spec_free(spec);
    return 0;
}

int dp_qpsk_generate(OpticalSignal *sig_x, OpticalSignal *sig_y,
                      const uint8_t *bits, int N_bits,
                      double symbol_rate_GBd, const double *rrc_taps,
                      int N_taps, int N_sps)
{
    if (!sig_x || !sig_y || !bits || N_bits < 4) return -1;

    /* DP-QPSK: 4 bits/symbol (2 per polarization) */
    int N_syms = N_bits / 4;

    /* Split bits between X and Y polarizations */
    for (int i = 0; i < N_syms; i++) {
        int bit_x_I = bits[4 * i + 0];
        int bit_x_Q = bits[4 * i + 1];
        int bit_y_I = bits[4 * i + 2];
        int bit_y_Q = bits[4 * i + 3];

        /* Interleave X and Y bits into separate arrays for generation */
        /* Simplified: generate independently */
    }

    /* Use qpsk_generate for each polarization separately */
    uint8_t *bits_x = (uint8_t*)malloc((size_t)(N_syms * 2));
    uint8_t *bits_y = (uint8_t*)malloc((size_t)(N_syms * 2));
    if (!bits_x || !bits_y) {
        free(bits_x); free(bits_y);
        return -1;
    }

    for (int i = 0; i < N_syms; i++) {
        bits_x[2*i]   = bits[4*i];
        bits_x[2*i+1] = bits[4*i+1];
        bits_y[2*i]   = bits[4*i+2];
        bits_y[2*i+1] = bits[4*i+3];
    }

    int ret = qpsk_generate(sig_x, bits_x, N_syms * 2, symbol_rate_GBd,
                             rrc_taps, N_taps, N_sps);
    if (ret == 0)
        ret = qpsk_generate(sig_y, bits_y, N_syms * 2, symbol_rate_GBd,
                             rrc_taps, N_taps, N_sps);

    free(bits_x); free(bits_y);
    return ret;
}

/* ---- Coherent Detection ------------------------------------------------ */

int coherent_receiver(const ComplexField *received_waveform, int N,
                       const ComplexField LO_field, double responsivity,
                       double bandwidth_GHz, double *I_out, double *Q_out)
{
    if (!received_waveform || !I_out || !Q_out) return -1;
    (void)bandwidth_GHz;

    /* Phase-diverse coherent detection:
     *
     * After 90° optical hybrid:
     *   I ∝ Re{E_sig · E_LO^*}
     *   Q ∝ Im{E_sig · E_LO^*}
     *
     * Balanced photodetector output:
     *   I_1 ∝ Re{E_sig · E_LO^*} + |E_sig|^2 + |E_LO|^2
     *   I_2 ∝ -Re{E_sig · E_LO^*} + |E_sig|^2 + |E_LO|^2
     *   I_out = I_1 - I_2 ∝ 2·Re{E_sig · E_LO^*}
     */
    for (int i = 0; i < N; i++) {
        ComplexField mixed = received_waveform[i] * conj(LO_field);
        I_out[i] = responsivity * creal(mixed);
        Q_out[i] = responsivity * cimag(mixed);
    }

    return 0;
}

double viterbi_viterbi_phase_estimate(const ComplexField *symbols,
                                       int N_syms, int M)
{
    if (!symbols || N_syms <= 0) return 0.0;

    /* Viterbi-Viterbi carrier phase estimation:
     *
     * θ_est = (1/M) · arg( Σ |r_k|^m · exp(j·M·arg(r_k)) )
     *
     * For QPSK: M = 4, raise to 4th power, average, divide angle by 4.
     */
    ComplexField sum = 0.0 + 0.0 * I;

    for (int k = 0; k < N_syms; k++) {
        double power = creal(symbols[k]) * creal(symbols[k])
                     + cimag(symbols[k]) * cimag(symbols[k]);

        /* r_k^M = |r_k|^M · exp(j·M·arg(r_k)) */
        ComplexField raised;
        if (M == 4) {
            /* Efficient 4th power */
            ComplexField r2 = symbols[k] * symbols[k];
            raised = r2 * r2;
        } else {
            double phase = carg(symbols[k]);
            double mag_M = pow(power, (double)M / 2.0);
            raised = mag_M * cexp(I * (double)M * phase);
        }

        sum += raised;
    }

    double phase_est = carg(sum) / (double)M;

    /* Phase ambiguity: M-PSK has M-fold ambiguity → resolve with known
     * pattern or differential coding.
     */
    return phase_est;
}

double blind_phase_search(const ComplexField *symbols, int N_syms,
                           const ModulationSpec *spec, int B)
{
    if (!symbols || !spec || N_syms <= 0 || B <= 0) return 0.0;

    /* Blind phase search: test B equally spaced phases,
     * choose the one with minimum distance to constellation.
     */
    double best_phase = 0.0;
    double min_dist = 1e30;

    for (int b = 0; b < B; b++) {
        double test_phase = (double)b * 2.0 * M_PI / (double)B;
        double total_dist = 0.0;

        for (int k = 0; k < N_syms; k++) {
            ComplexField rotated = symbols[k] * cexp(-I * test_phase);

            /* Find nearest constellation point */
            double min_d = 1e30;
            for (int c = 0; c < spec->const_size; c++) {
                ComplexField pt = spec->constellation[c].in_phase
                                + I * spec->constellation[c].quadrature;
                double di = creal(rotated) - creal(pt);
                double dq = cimag(rotated) - cimag(pt);
                double d2 = di * di + dq * dq;
                if (d2 < min_d) min_d = d2;
            }
            total_dist += min_d;
        }

        if (total_dist < min_dist) {
            min_dist = total_dist;
            best_phase = test_phase;
        }
    }

    return best_phase;
}

int ddlms_equalizer_alloc(DDLMS_Equalizer *eq, int N_taps, double mu)
{
    if (!eq || N_taps <= 0) return -1;

    eq->N_taps = N_taps;
    eq->mu     = mu;

    size_t size = (size_t)N_taps * sizeof(ComplexField);
    eq->w_xx = (ComplexField*)calloc(1, size);
    eq->w_xy = (ComplexField*)calloc(1, size);
    eq->w_yx = (ComplexField*)calloc(1, size);
    eq->w_yy = (ComplexField*)calloc(1, size);

    if (!eq->w_xx || !eq->w_xy || !eq->w_yx || !eq->w_yy) {
        ddlms_equalizer_free(eq);
        return -1;
    }

    /* Center tap initialization */
    eq->w_xx[N_taps / 2] = 1.0 + 0.0 * I;
    eq->w_yy[N_taps / 2] = 1.0 + 0.0 * I;

    return 0;
}

void ddlms_equalizer_free(DDLMS_Equalizer *eq)
{
    if (!eq) return;
    if (eq->w_xx) free(eq->w_xx);
    if (eq->w_xy) free(eq->w_xy);
    if (eq->w_yx) free(eq->w_yx);
    if (eq->w_yy) free(eq->w_yy);
    eq->w_xx = eq->w_xy = eq->w_yx = eq->w_yy = NULL;
}

ComplexField ddlms_process(DDLMS_Equalizer *eq,
                            ComplexField x_in, ComplexField y_in)
{
    /* DD-LMS sample processing: returns equalized output.
     *
     * Note: full implementation would require buffering and updating
     * tap weights based on error signal. This is the feedforward part.
     * Full adaptive update requires maintaining a buffer of recent inputs.
     */
    ComplexField out_x = 0.0 + 0.0 * I;
    ComplexField out_y = 0.0 + 0.0 * I;

    /* Simplified: single tap (for demonstration of structure) */
    out_x = eq->w_xx[eq->N_taps/2] * x_in + eq->w_xy[eq->N_taps/2] * y_in;
    out_y = eq->w_yx[eq->N_taps/2] * x_in + eq->w_yy[eq->N_taps/2] * y_in;

    (void)out_y;
    return out_x;
}

int symbol_decision(ComplexField received, const ModulationSpec *spec)
{
    if (!spec || !spec->constellation || spec->const_size == 0) return -1;

    double min_d = 1e30;
    int min_idx = 0;

    for (int i = 0; i < spec->const_size; i++) {
        ComplexField pt = spec->constellation[i].in_phase
                        + I * spec->constellation[i].quadrature;
        double di = creal(received) - creal(pt);
        double dq = cimag(received) - cimag(pt);
        double d2 = di * di + dq * dq;
        if (d2 < min_d) { min_d = d2; min_idx = i; }
    }

    return min_idx;
}

double evm_rms_percent(const ComplexField *received,
                        const ComplexField *ideal, int N_syms)
{
    if (!received || !ideal || N_syms <= 0) return 0.0;

    double sum_err2 = 0.0;
    double sum_ref2 = 0.0;

    for (int i = 0; i < N_syms; i++) {
        double di = creal(received[i]) - creal(ideal[i]);
        double dq = cimag(received[i]) - cimag(ideal[i]);
        sum_err2 += di * di + dq * dq;

        double ri = creal(ideal[i]);
        double rq = cimag(ideal[i]);
        sum_ref2 += ri * ri + rq * rq;
    }

    if (sum_ref2 < 1e-20) return 0.0;
    return 100.0 * sqrt(sum_err2 / sum_ref2);
}

/* ---- BER vs SNR curves ------------------------------------------------- */

/* Forward declaration of local erfc (avoid conflict with math.h erfc) */
static double local_erfc(double x);

void ber_vs_snr_curve(ModulationFormat fmt, double *snr_db, double *ber,
                       int N_points, double snr_min, double snr_max)
{
    if (!snr_db || !ber || N_points <= 0) return;

    double step = (snr_max - snr_min) / (double)(N_points - 1);

    for (int i = 0; i < N_points; i++) {
        double snr = snr_min + step * (double)i;
        snr_db[i] = snr;
        double snr_lin = pow(10.0, snr / 10.0);

        switch (fmt) {
            case MOD_OOK_NRZ:
            case MOD_OOK_RZ:
                /* OOK: BER = 0.5·local_erfc(√(SNR/2)) */
                ber[i] = 0.5 * local_erfc(sqrt(snr_lin / 2.0));
                break;
            case MOD_BPSK:
                ber[i] = 0.5 * local_erfc(sqrt(snr_lin));
                break;
            case MOD_QPSK:
                ber[i] = 0.5 * local_erfc(sqrt(snr_lin));
                break;
            case MOD_16QAM:
                ber[i] = ber_mqam_coherent(16, snr_lin / 4.0);
                break;
            case MOD_64QAM:
                ber[i] = ber_mqam_coherent(64, snr_lin / 6.0);
                break;
            default:
                ber[i] = 0.5 * local_erfc(sqrt(snr_lin));
        }
    }
}

/* Local erfc for this file (copied from fiber_system.c) */
static double local_erfc(double x)
{
    if (x < 0.0) return 2.0 - local_erfc(-x);
    double p  = 0.3275911;
    double a1 = 0.254829592;
    double a2 = -0.284496736;
    double a3 = 1.421413741;
    double a4 = -1.453152027;
    double a5 = 1.061405429;
    double t = 1.0 / (1.0 + p * x);
    double y = ((((a5 * t + a4) * t + a3) * t + a2) * t + a1) * t;
    return y * exp(-x * x);
}
