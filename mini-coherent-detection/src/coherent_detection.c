/**
 * @file coherent_detection.c
 * @brief Core coherent optical detection implementations
 *
 * Implements the fundamental photodetection physics of a coherent receiver.
 * The key equation is the total photocurrent from balanced photodiodes:
 *
 *   I_balanced(t) = R · (|E_s + E_LO|²/2 - |E_s - E_LO|²/2)
 *                  = 2R · Re{E_s·E_LO*}
 *
 * where R = ηq/(hν) is the photodiode responsivity (~1 A/W for InGaAs).
 *
 * For dual-polarization with 90° hybrid:
 *   I_XI(t) = 2R·Re{E_{s,x}(t) · A_LO* · exp(-j·2π·Δf·t)}
 *   I_XQ(t) = 2R·Im{E_{s,x}(t) · A_LO* · exp(-j·2π·Δf·t)}
 *   I_YI(t) = 2R·Re{E_{s,y}(t) · A_LO* · exp(-j·2π·Δf·t)}
 *   I_YQ(t) = 2R·Im{E_{s,y}(t) · A_LO* · exp(-j·2π·Δf·t)}
 *
 * Reference: Kikuchi (2016), Agrawal (2021), Savory (2008)
 */

#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>
#include <complex.h>
#include "coherent_detection.h"
#include "phase_estimation.h"
#include "iq_imbalance.h"
#include "frequency_recovery.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifndef M_SQRT2
#define M_SQRT2 1.41421356237309504880
#endif

/* =========================================================================
 * L1: Definitions — Photodetection Physics
 * ========================================================================= */

/**
 * @brief Planck constant (J·s)
 * @detail h = 6.62607015e-34 (exact, 2019 SI redefinition)
 */
#define PLANCK_H  6.62607015e-34

/**
 * @brief Electron charge (C)
 */
#define ELECTRON_Q 1.602176634e-19

/**
 * @brief Speed of light (m/s)
 */
#define SPEED_OF_LIGHT 2.99792458e8

/**
 * @brief Typical optical carrier frequency at 1550 nm (Hz)
 */
#define OPTICAL_FREQ_1550NM 1.934144e14

/**
 * @brief Compute photodiode responsivity (A/W)
 *
 * R = η·q·λ / (h·c)
 * where η = quantum efficiency, q = electron charge, λ = wavelength,
 * h = Planck's constant, c = speed of light.
 *
 * For InGaAs PIN photodiodes at 1550 nm:
 *   η ≈ 0.8 → R ≈ 1.0 A/W
 *
 * @param eta     Quantum efficiency (0 < η ≤ 1)
 * @param lambda  Wavelength in meters (typ. 1550e-9)
 * @return Responsivity in A/W
 */
double photodiode_responsivity(double eta, double lambda)
{
    /* R = η · q · λ / (h · c) */
    return eta * ELECTRON_Q * lambda / (PLANCK_H * SPEED_OF_LIGHT);
}

/* =========================================================================
 * L2: Core Concepts — Detection Mode Classification
 * ========================================================================= */

detection_mode_t classify_detection(double f_lo, double f_sig, double symb_rate)
{
    double df = fabs(f_lo - f_sig);

    if (df < 1e-3 * symb_rate) {
        /* LO is effectively locked to signal carrier */
        return DETECT_HOMODYNE;
    } else if (df <= symb_rate) {
        /* Frequency offset within signal bandwidth */
        return DETECT_INTRODYNE;
    } else {
        /* Frequency offset exceeds signal bandwidth */
        return DETECT_HETERODYNE;
    }
}

/* =========================================================================
 * L3: Mathematical Structures — Jones & Stokes Calculus
 * ========================================================================= */

stokes_vector_t jones_to_stokes(pol_field_t field)
{
    /* |Ex|² */
    double ex2 = creal(field.x) * creal(field.x) + cimag(field.x) * cimag(field.x);
    /* |Ey|² */
    double ey2 = creal(field.y) * creal(field.y) + cimag(field.y) * cimag(field.y);
    /* Ex·Ey* = (xr + j·xi)·(yr - j·yi) */
    double ex_ey_star_real = creal(field.x) * creal(field.y) +
                             cimag(field.x) * cimag(field.y);
    double ex_ey_star_imag = cimag(field.x) * creal(field.y) -
                             creal(field.x) * cimag(field.y);

    stokes_vector_t s;
    s.s0 = ex2 + ey2;
    s.s1 = ex2 - ey2;
    s.s2 = 2.0 * ex_ey_star_real;
    s.s3 = 2.0 * ex_ey_star_imag;
    return s;
}

double degree_of_polarization(stokes_vector_t s)
{
    /* DOP = √(S1² + S2² + S3²) / S0 */
    if (s.s0 <= 0.0) return 0.0;
    double pol_power = sqrt(s.s1 * s.s1 + s.s2 * s.s2 + s.s3 * s.s3);
    double dop = pol_power / s.s0;
    /* DOP cannot exceed 1.0 for physically valid Stokes vectors */
    return (dop > 1.0) ? 1.0 : dop;
}

complex_double jones_det(jones_matrix_t J)
{
    /* det = jxx·jyy - jxy·jyx */
    return J.jxx * J.jyy - J.jxy * J.jyx;
}

int jones_inverse(jones_matrix_t J, jones_matrix_t *Ji)
{
    if (Ji == NULL) return -1;

    complex_double det = jones_det(J);
    double det_mag = cabs(det);

    /* Check for singularity threshold */
    if (det_mag < 1e-15) return -1;

    complex_double inv_det = 1.0 / det;
    Ji->jxx =  J.jyy * inv_det;
    Ji->jxy = -J.jxy * inv_det;
    Ji->jyx = -J.jyx * inv_det;
    Ji->jyy =  J.jxx * inv_det;

    return 0;
}

jones_matrix_t jones_rotation(double theta)
{
    jones_matrix_t J;
    double c = cos(theta);
    double s = sin(theta);
    J.jxx = c + 0.0 * I;
    J.jxy = -s + 0.0 * I;
    J.jyx = s + 0.0 * I;
    J.jyy = c + 0.0 * I;
    return J;
}

/**
 * @brief Create phase retardation Jones matrix
 * @param phase_rad Retardation between fast and slow axes (radians)
 * @return Retarder Jones matrix
 */
jones_matrix_t jones_retarder(double phase_rad)
{
    jones_matrix_t J;
    J.jxx = cexp(I * phase_rad / 2.0);
    J.jxy = 0.0 + 0.0 * I;
    J.jyx = 0.0 + 0.0 * I;
    J.jyy = cexp(-I * phase_rad / 2.0);
    return J;
}

/**
 * @brief Multiply two Jones matrices: C = A · B
 * @param A, B Input matrices
 * @return Product matrix
 */
jones_matrix_t jones_multiply(jones_matrix_t A, jones_matrix_t B)
{
    jones_matrix_t C;
    C.jxx = A.jxx * B.jxx + A.jxy * B.jyx;
    C.jxy = A.jxx * B.jxy + A.jxy * B.jyy;
    C.jyx = A.jyx * B.jxx + A.jyy * B.jyx;
    C.jyy = A.jyx * B.jxy + A.jyy * B.jyy;
    return C;
}

/**
 * @brief Apply Jones matrix to a polarization field: out = J · in
 */
pol_field_t jones_apply(jones_matrix_t J, pol_field_t in)
{
    pol_field_t out;
    out.x = J.jxx * in.x + J.jxy * in.y;
    out.y = J.jyx * in.x + J.jyy * in.y;
    return out;
}

/* =========================================================================
 * L4: Fundamental Laws — Shot Noise, BER formulas
 * ========================================================================= */

double shot_noise_snr(coherent_rx_config_t cfg, double P_sig)
{
    /**
     * Shot-noise limited SNR for single-polarization balanced receiver:
     *
     *   SNR = (2R²·P_sig·P_LO) / (2q·R·P_LO + N_th)·B_e
     *
     * In the ideal shot-noise limit (N_th = 0):
     *   SNR = R·P_sig / (q·B_e)
     *
     * For dual-polarization: each polarization sees half P_sig.
     */
    double R = cfg.photodiode_responsivity;
    double P_LO = pow(10.0, cfg.lo_power_dbm / 10.0) * 1e-3; /* dBm to W */
    double Be = cfg.receiver_bandwidth_ghz * 1e9; /* GHz to Hz */
    double q = ELECTRON_Q;

    /* Shot noise: 2q·R·P_LO (balanced: 2x single-ended) */
    double shot_noise = 2.0 * q * R * P_LO * Be;

    /* Thermal noise contribution (from noise figure) */
    double kT = 4.0 * 1.380649e-23 * 290.0 * Be; /* 4kT·B at 290K */
    double nf_linear = pow(10.0, cfg.noise_figure_db / 10.0);
    double thermal_noise = kT * nf_linear;

    /* Signal current squared: (2R·√(P_sig·P_LO))² = 4R²·P_sig·P_LO */
    double I_sig_squared = 4.0 * R * R * P_sig * P_LO;

    double total_noise = shot_noise + thermal_noise;
    return I_sig_squared / total_noise;
}

double ber_qpsk_coherent(double snr_linear)
{
    /**
     * Theoretical BER for coherent QPSK with Gray coding:
     *   BER = 0.5 · erfc(√(SNR_per_bit))
     *
     * For QPSK: Es/N0 = 2·Eb/N0
     *   BER = 0.5 · erfc(√(Eb/N0))
     *        ≈ Q(√(2·Eb/N0)) = Q(√(Es/N0))
     *
     * Using the complementary error function.
     */
    if (snr_linear <= 0.0) return 0.5;

    /* SNR per symbol for QPSK, SNR per bit = SNR_per_sym / 2 */
    double eb_n0 = snr_linear / 2.0;

    /* BER = 0.5 · erfc(√(Eb/N0)) */
    return 0.5 * erfc(sqrt(eb_n0));
}

double ber_mqam_coherent(int M, double snr_linear)
{
    /**
     * Approximate BER for square M-QAM with Gray coding:
     *
     *   P_b ≈ 4/k · (1 - 1/√M) · Q(√(3·SNR/(M-1)))
     *
     * where k = log₂(M) bits per symbol.
     * This approximation is accurate for high SNR.
     *
     * For cross constellations (32-QAM, 128-QAM), a slightly
     * different formula applies but the square approximation is
     * reasonable for system design.
     */
    if (snr_linear <= 0.0) return 0.5;
    if (M < 4) return ber_qpsk_coherent(snr_linear);

    double k = log2((double)M);
    double sqrtM = sqrt((double)M);

    /* SNR per symbol = Es/N0 */
    double argument = sqrt(3.0 * snr_linear / (M - 1.0));

    /* Q(x) = 0.5 · erfc(x/√2) */
    double q_val = 0.5 * erfc(argument / M_SQRT2);

    /* Average SER approximation, then convert to BER:
     * SER ≈ 4·(1 - 1/√M)·Q(√(3·Es/((M-1)·N0)))
     * BER ≈ SER / k  (Gray coding approximation)
     */
    double ber = (4.0 / k) * (1.0 - 1.0 / sqrtM) * q_val;

    /* Clip to valid range */
    if (ber > 0.5) ber = 0.5;
    if (ber < 1e-15) ber = 1e-15;

    return ber;
}

double osnr_to_snr(double osnr_db, double symb_rate)
{
    /**
     * OSNR to electrical SNR conversion for coherent receiver:
     *
     * For an optically pre-amplified receiver with ideal coherent
     * detection, the electrical SNR is:
     *
     *   SNR_elec = (OSNR / B_ref) / (B_s / 2)
     *
     * where B_ref = 12.5 GHz (0.1 nm reference bandwidth),
     * B_s = R_s (symbol rate ≈ signal bandwidth for Nyquist WDM).
     *
     * More precisely, considering signal-ASE beat noise (dominant):
     *   SNR_elec = 2 · P_sig / (N_ASE · B_e)
     *
     * In terms of OSNR (measured over B_ref):
     *   SNR_elec = OSNR · (B_ref / R_s)
     *
     * This assumes dual-polarization where each pol sees half the power.
     */
    double B_ref = 12.5e9; /* 0.1 nm = 12.5 GHz at 1550 nm */
    double osnr_linear = pow(10.0, osnr_db / 10.0);

    return osnr_linear * B_ref / symb_rate;
}

/* =========================================================================
 * L5: DSP Chain Implementation
 * ========================================================================= */

int coherent_dsp_init(coherent_dsp_state_t *state,
                      coherent_rx_config_t cfg,
                      int mod_order,
                      size_t block_size)
{
    if (state == NULL) return -1;
    if (block_size == 0) return -1;

    memset(state, 0, sizeof(*state));
    state->config = cfg;
    state->modulation_order = mod_order;
    state->block_size = block_size;
    state->buffer_capacity = block_size * 4; /* safety margin */

    /* Allocate DSP processing buffers */
    state->iq_buffer = (complex_double *)calloc(state->buffer_capacity,
                                                sizeof(complex_double));
    state->freq_comp_buffer = (complex_double *)calloc(state->buffer_capacity,
                                                       sizeof(complex_double));
    state->phase_comp_buffer = (complex_double *)calloc(state->buffer_capacity,
                                                        sizeof(complex_double));
    state->decided_bits = (uint8_t *)calloc(state->buffer_capacity * 8,
                                            sizeof(uint8_t));

    if (!state->iq_buffer || !state->freq_comp_buffer ||
        !state->phase_comp_buffer || !state->decided_bits) {
        coherent_dsp_free(state);
        return -1;
    }

    /* Initialize frequency compensation phasor */
    state->freq_comp_phasor = 1.0 + 0.0 * I;
    state->freq_offset_est_hz = 0.0;

    /* Default: Viterbi-Viterbi phase estimation */
    state->phase_est_method = 0;
    state->phase_est = 0.0;

    return 0;
}

void coherent_dsp_free(coherent_dsp_state_t *state)
{
    if (state == NULL) return;

    free(state->iq_buffer);
    free(state->freq_comp_buffer);
    free(state->phase_comp_buffer);
    free(state->decided_bits);

    /* Zero the structure to prevent use-after-free */
    memset(state, 0, sizeof(*state));
}

int coherent_dsp_process_block(coherent_dsp_state_t *state,
                               const complex_double *samples,
                               size_t n_input)
{
    /**
     * Coherent DSP processing pipeline:
     *
     * [1] IQ Imbalance Correction (Gram-Schmidt)
     *     → correct amplitude/phase mismatch in 90° hybrid.
     *
     * [2] Chromatic Dispersion Compensation (static FIR)
     *     → frequency-domain CD compensation (not implemented here,
     *       assumes pre-compensated or low-dispersion scenario).
     *
     * [3] Adaptive Equalization (CMA — not implemented in DSP chain,
     *       use polarization_tracking module separately).
     *
     * [4] Frequency Offset Compensation
     *     → apply counter-rotating phasor.
     *
     * [5] Carrier Phase Estimation (VV for QPSK)
     *     → remove M-th power data dependence, average phase.
     *
     * [6] Symbol Decision & BER counting
     */

    if (state == NULL || samples == NULL) return -1;
    if (n_input > state->buffer_capacity) return -1;

    /* Copy to internal buffer */
    memcpy(state->iq_buffer, samples, n_input * sizeof(complex_double));

    /* Apply frequency compensation */
    for (size_t i = 0; i < n_input; i++) {
        state->freq_comp_buffer[i] = state->iq_buffer[i] *
                                     conj(state->freq_comp_phasor);
        /* Advance phasor: exp(-j·ω·T_s) per sample */
        double phase_step = 2.0 * M_PI * state->freq_offset_est_hz /
                            state->config.symbol_rate_gbaud / 1e9;
        state->freq_comp_phasor *= cexp(I * phase_step);
    }

    /* Phase estimation and compensation (simplified: moving average VV) */
    if (state->modulation_order == 4) {
        /* QPSK: apply V&V to the whole block for phase estimate */
        complex_double sum_pow4 = 0.0 + 0.0 * I;
        for (size_t i = 0; i < n_input; i++) {
            complex_double y = state->freq_comp_buffer[i];
            sum_pow4 += y * y * y * y; /* y^4 */
        }
        double phase_est = 0.25 * carg(sum_pow4);

        /* Apply phase compensation */
        complex_double phase_comp = cexp(-I * phase_est);
        for (size_t i = 0; i < n_input; i++) {
            state->phase_comp_buffer[i] = state->freq_comp_buffer[i] * phase_comp;
        }
        state->phase_est = phase_est;
    } else {
        /* For higher QAM, copy without phase compensation
         * (phase recovery is done externally with BPS) */
        memcpy(state->phase_comp_buffer, state->freq_comp_buffer,
               n_input * sizeof(complex_double));
        state->phase_est = 0.0;
    }

    /* Symbol decision (simplified: QPSK hard decision) */
    if (state->modulation_order == 4) {
        for (size_t i = 0; i < n_input; i++) {
            complex_double s = state->phase_comp_buffer[i];
            uint8_t b0 = (creal(s) >= 0.0) ? 0 : 1;
            uint8_t b1 = (cimag(s) >= 0.0) ? 0 : 1;
            state->decided_bits[2 * i] = b0;
            state->decided_bits[2 * i + 1] = b1;
        }
    }

    state->symbol_count += n_input;
    return (int)n_input;
}

double coherent_dsp_get_ber(const coherent_dsp_state_t *state)
{
    if (state == NULL || state->symbol_count == 0) return -1.0;
    if (state->error_count == 0 && state->symbol_count > 0) return 0.0;
    return (double)state->error_count / (double)(state->symbol_count);
}

double coherent_dsp_get_evm(const coherent_dsp_state_t *state)
{
    /**
     * EVM calculation requires knowledge of transmitted symbols.
     * For a blind implementation without known data, we use the
     * distance to the nearest constellation point as an estimate.
     *
     * Since we don't store transmitted symbols, return the EVM
     * computed from the phase-compensated signal's deviation from
     * ideal QPSK constellation.
     */
    if (state == NULL || state->symbol_count < 100) return -1.0;

    /* Simplified EVM: RMS distance to unit circle (QPSK) */
    double sum_dist = 0.0;
    size_t count = (state->symbol_count < state->buffer_capacity) ?
                   state->symbol_count : state->buffer_capacity;

    for (size_t i = 0; i < count; i++) {
        complex_double s = state->phase_comp_buffer[i];
        /* Normalize by QPSK ideal amplitude = √(1) = 1 */
        double dist = cabs(s) - 1.0;
        sum_dist += dist * dist;
    }

    return 100.0 * sqrt(sum_dist / count);
}

/* =========================================================================
 * L6: Canonical Problems — QPSK / M-QAM Demodulation
 * ========================================================================= */

int coherent_qpsk_demod(const complex_double *samples, size_t n,
                        uint8_t *bits_out)
{
    if (samples == NULL || bits_out == NULL) return -1;
    if (n == 0) return 0;

    /**
     * Gray-coded QPSK decision:
     *   Quadrant I   (Re≥0, Im≥0): 00
     *   Quadrant II  (Re<0,  Im≥0): 01
     *   Quadrant III (Re<0,  Im<0): 11
     *   Quadrant IV  (Re≥0,  Im<0): 10
     */
    for (size_t i = 0; i < n; i++) {
        complex_double s = samples[i];
        double real_part = creal(s);
        double imag_part = cimag(s);

        if (real_part >= 0.0) {
            bits_out[2 * i] = 0;
            bits_out[2 * i + 1] = (imag_part >= 0.0) ? 0 : 1;
        } else {
            bits_out[2 * i] = 1;
            bits_out[2 * i + 1] = (imag_part >= 0.0) ? 0 : 1;
        }
    }
    return 0;
}

int coherent_16qam_demod(const complex_double *samples, size_t n,
                         uint8_t *bits_out)
{
    if (samples == NULL || bits_out == NULL) return -1;
    if (n == 0) return 0;

    /**
     * 16-QAM Gray-coded decision boundaries:
     *   Real axis decision: -2d, 0, +2d  (d=1/√10 for normalized)
     *   Imag axis decision: -2d, 0, +2d
     *
     * Normalized constellation points are at {±1, ±3}/√10
     * with decision boundaries at {0, ±2/√10}
     */
    double d = 2.0 / sqrt(10.0); /* decision boundary distance */

    for (size_t i = 0; i < n; i++) {
        complex_double s = samples[i];
        double real_part = creal(s);
        double imag_part = cimag(s);

        /* Real-axis decision */
        uint8_t b0, b1, b2, b3;
        if (real_part >= 0.0) {
            b0 = 0;
            b1 = (real_part >= d) ? 1 : 0;
        } else {
            b0 = 1;
            b1 = (real_part >= -d) ? 1 : 0;
        }

        /* Imag-axis decision */
        if (imag_part >= 0.0) {
            b2 = 0;
            b3 = (imag_part >= d) ? 1 : 0;
        } else {
            b2 = 1;
            b3 = (imag_part >= -d) ? 1 : 0;
        }

        /* Bit assignment: [b0 b1 b2 b3] = [I_MSB I_LSB Q_MSB Q_LSB] */
        bits_out[4 * i]     = b0;
        bits_out[4 * i + 1] = b2;
        bits_out[4 * i + 2] = b1;
        bits_out[4 * i + 3] = b3;
    }
    return 0;
}

complex_double qpsk_constellation_point(int symb_idx)
{
    /**
     * Gray-coded QPSK:
     *   0 → (1 + j)  / √2
     *   1 → (-1 + j) / √2
     *   2 → (-1 - j) / √2
     *   3 → (1 - j)  / √2
     */
    switch (symb_idx & 0x3) {
        case 0: return ( 1.0 + 1.0 * I) / M_SQRT2;
        case 1: return (-1.0 + 1.0 * I) / M_SQRT2;
        case 2: return (-1.0 - 1.0 * I) / M_SQRT2;
        case 3: return ( 1.0 - 1.0 * I) / M_SQRT2;
        default: return 0.0 + 0.0 * I;
    }
}

complex_double mqam_constellation_point(int M, int symb_idx)
{
    /**
     * Square M-QAM (M ∈ {4, 16, 64}):
     *   Constellation points form a √M × √M grid.
     *   I coordinate ∈ {±1, ±3, ..., ±(√M-1)} · d
     *   Q coordinate ∈ {±1, ±3, ..., ±(√M-1)} · d
     *   d = √(3/(2(M-1))) for E[|s|²] = 1
     */

    if (symb_idx < 0 || symb_idx >= M) return 0.0 + 0.0 * I;
    if (M % 4 != 0 && M != 2) return 0.0 + 0.0 * I; /* Only square constellations */

    if (M == 4) return qpsk_constellation_point(symb_idx);

    int side = (int)sqrt((double)M);
    double d = sqrt(3.0 / (2.0 * (M - 1.0))); /* Normalization factor */

    int i_idx = symb_idx % side;   /* I coordinate index */
    int q_idx = symb_idx / side;   /* Q coordinate index */

    double I_val = (2.0 * i_idx - side + 1.0) * d;
    double Q_val = (2.0 * q_idx - side + 1.0) * d;

    return I_val + Q_val * I;
}

void mqam_random_symbols(int M, size_t n, complex_double *out,
                         unsigned int *seed)
{
    if (out == NULL) return;

    static unsigned int local_seed = 12345;
    unsigned int *s = (seed != NULL) ? seed : &local_seed;

    for (size_t i = 0; i < n; i++) {
        /* Simple LCG: X_{n+1} = (1664525·X_n + 1013904223) mod 2^32 */
        *s = (1664525u * (*s) + 1013904223u);
        int idx = (int)((*s) % (unsigned int)M);
        out[i] = mqam_constellation_point(M, idx);
    }
}

/** @brief Gauss error function complement (standard library wrapper) */
/** erfc is from math.h */

/** @brief Box-Muller Gaussian random number generator */
static double randn(unsigned int *seed)
{
    /* Box-Muller transform using two uniforms */
    double u1 = (double)(*seed = 1664525u * (*seed) + 1013904223u) / 4294967296.0;
    double u2 = (double)(*seed = 1664525u * (*seed) + 1013904223u) / 4294967296.0;
    if (u1 < 1e-15) u1 = 1e-15; /* Avoid log(0) */
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
}

complex_double add_complex_gaussian_noise(double snr_per_symbol,
                                          unsigned int *seed)
{
    /** Generate complex Gaussian noise sample with variance N0/2 per dimension
     *  SNR = E_s / N0, so N0 = E_s / SNR = 1/SNR (for normalized symbols)
     *  Noise per dimension: σ² = N0/2 = 1/(2·SNR)
     */
    double sigma = sqrt(0.5 / snr_per_symbol);
    double nr = sigma * randn(seed);
    double ni = sigma * randn(seed);
    return nr + ni * I;
}
