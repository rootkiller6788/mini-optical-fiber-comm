/**
 * ex3_coherent_qpsk.c — Coherent QPSK Transmission Demo
 *
 * Demonstrates end-to-end coherent optical QPSK transmission:
 *   1. Generate random bit stream
 *   2. Encode into QPSK symbols with Gray mapping
 *   3. Apply root-raised-cosine pulse shaping
 *   4. Add AWGN (amplified spontaneous emission noise)
 *   5. Coherent detection with carrier phase recovery
 *   6. Symbol decision and BER calculation
 *
 * Compares measured BER against theoretical expectation.
 *
 * Reference: Kikuchi, "Fundamentals of Coherent Optical Fiber
 *            Communications", IEEE JLT 2016
 *            Savory, "Digital Coherent Optical Receivers", JSTQE 2010
 *
 * L6 (Canonical Problem): Coherent QPSK transmission and detection
 * L7 (Applications): DSP-based coherent receiver for 100G/400G systems
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <time.h>
#include <assert.h>

#include "../include/fiber_types.h"
#include "../include/fiber_modulation.h"
#include "../include/fiber_types.h"
#include "../include/fiber_modulation.h"
#include "../include/fiber_system.h"
#include "../include/fiber_propagation.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Forward declaration */
static double complex_sqnorm(ComplexField z);

/* ---- Simple PRNG (for reproducibility without external deps) ------------ */

static unsigned int lcg_state = 123456789;

static unsigned int lcg_rand(void)
{
    lcg_state = lcg_state * 1103515245 + 12345;
    return lcg_state;
}

static double rand_uniform(void)
{
    return (double)(lcg_rand() & 0x7FFFFFFF) / 2147483648.0;
}

static double rand_gaussian(void)
{
    /* Box-Muller transform */
    double u1 = rand_uniform();
    double u2 = rand_uniform();
    if (u1 < 1e-9) u1 = 1e-9;
    return sqrt(-2.0 * log(u1)) * cos(2.0 * M_PI * u2);
}

int main(void)
{
    printf("\n============================================\n");
    printf("  Example 3: Coherent QPSK Transmission\n");
    printf("============================================\n\n");

    /* ---- System Parameters ---- */
    int    N_bits           = 100000;   /* Number of bits to transmit */
    double symbol_rate_GBd  = 32.0;     /* 32 GBaud (64 Gbps with QPSK) */
    double roll_off         = 0.1;      /* RRC roll-off factor */
    int    span             = 6;        /* Filter span in symbols */
    int    N_sps            = 4;        /* Samples per symbol */

    /* ---- Generate RRC Filter ---- */
    int N_taps = 2 * span * N_sps + 1;
    double *rrc_taps = (double*)malloc((size_t)N_taps * sizeof(double));
    rrc_filter_taps(rrc_taps, span, N_sps, 1.0 / symbol_rate_GBd, roll_off);

    printf("RRC filter: %d taps, α = %.1f\n", N_taps, roll_off);

    /* ---- Generate Random Bits ---- */
    int N_symbols = N_bits / 2;  /* QPSK: 2 bits/symbol */
    uint8_t *bits = (uint8_t*)malloc((size_t)N_bits * sizeof(uint8_t));
    for (int i = 0; i < N_bits; i++) {
        bits[i] = (uint8_t)(rand_uniform() > 0.5 ? 1 : 0);
    }

    /* ---- Create QPSK Constellation ---- */
    ModulationSpec *spec = modulation_spec_create(MOD_QPSK);
    constellation_generate(spec);

    printf("Modulation: %s, %d bits/symbol\n",
           modulation_format_name(MOD_QPSK), spec->bits_per_symbol);
    printf("Constellation points: %d, d_min = %.4f\n",
           spec->const_size, constellation_d_min(spec));
    printf("Average symbol energy: %.4f\n", constellation_avg_energy(spec));

    /* ---- QPSK Signal Generation ---- */
    /* Estimate signal array size: N_symbols * N_sps + N_taps */
    int N_signal = N_symbols * N_sps + N_taps + 100;
    OpticalSignal *sig = optical_signal_alloc(N_signal > 16384 ? 16384 : N_signal,
                                                (double)N_signal * 0.1);
    if (!sig) {
        printf("Failed to allocate signal\n");
        free(bits); free(rrc_taps); modulation_spec_free(spec);
        return 1;
    }

    int ret = qpsk_generate(sig, bits, N_bits, symbol_rate_GBd,
                             rrc_taps, N_taps, N_sps);
    printf("QPSK waveform generated: %d samples\n", sig->N);

    /* ---- Add AWGN ---- */
    double snr_per_bit_dB = 8.0;  /* Test SNR */
    double snr_per_bit_lin = pow(10.0, snr_per_bit_dB / 10.0);
    /* SNR per symbol = 2× SNR per bit for QPSK */
    double snr_per_sym_lin = 2.0 * snr_per_bit_lin;

    /* Signal power */
    double P_sig = 0.0;
    for (int i = 0; i < sig->N; i++) {
        P_sig += complex_sqnorm(sig->samples[i]);
    }
    P_sig /= (double)sig->N;

    /* Noise standard deviation: σ^2 = P_sig / SNR */
    double sigma = sqrt(P_sig / snr_per_sym_lin);

    ComplexField *noisy = (ComplexField*)malloc((size_t)sig->N * sizeof(ComplexField));
    for (int i = 0; i < sig->N; i++) {
        double nI = rand_gaussian() * sigma;
        double nQ = rand_gaussian() * sigma;
        noisy[i] = sig->samples[i] + nI + I * nQ;
    }

    /* ---- Matched Filter ---- */
    ComplexField *rx_symbols = (ComplexField*)malloc(
        (size_t)(N_symbols + 10) * sizeof(ComplexField));
    int N_rx = 0;
    matched_filter(noisy, sig->N, rrc_taps, N_taps, N_sps,
                    rx_symbols, &N_rx);

    printf("Matched filter output: %d symbols\n", N_rx);

    /* ---- Carrier Phase Recovery (Viterbi-Viterbi) ---- */
    double phase_est = viterbi_viterbi_phase_estimate(rx_symbols, N_rx, 4);
    printf("Phase estimate (VV): %.3f rad\n", phase_est);

    /* ---- Symbol Decision and BER ---- */
    int errors = 0;
    int total_decoded = 0;

    for (int i = 0; i < N_rx && i < N_symbols; i++) {
        /* Apply phase correction */
        ComplexField corrected = rx_symbols[i] * cexp(-I * phase_est);

        /* Symbol decision */
        int dec_idx = symbol_decision(corrected, spec);
        if (dec_idx < 0) { errors++; total_decoded++; continue; }

        /* Get transmitted bits for this symbol */
        int tx_I = bits[2 * i];
        int tx_Q = bits[2 * i + 1];

        /* Decode received bits from constellation index */
        /* Compare bits */
        uint8_t tx_bits = spec->constellation[dec_idx].bits;
        /* For QPSK with our encoding: */
        int rx_I = 0, rx_Q = 0;
        /* Simplified: index 0→(0,0), 1→(1,0), 2→(1,1), 3→(0,1) */
        /* Reverse mapping from Gray constellation */
        if (dec_idx == 0) { rx_I = 0; rx_Q = 0; }
        else if (dec_idx == 1) { rx_I = 1; rx_Q = 0; }
        else if (dec_idx == 2) { rx_I = 1; rx_Q = 1; }
        else { rx_I = 0; rx_Q = 1; }

        if (rx_I != tx_I) errors++;
        if (rx_Q != tx_Q) errors++;
        total_decoded += 2;
    }

    double ber_measured = (double)errors / (double)total_decoded;
    double ber_theory   = ber_qpsk_coherent(snr_per_bit_lin);

    printf("\n---- Results ----\n");
    printf("Transmitted bits:    %d\n", N_bits);
    printf("Decoded bits:        %d\n", total_decoded);
    printf("Bit errors:          %d\n", errors);
    printf("Measured BER:        %.2e\n", ber_measured);
    printf("Theoretical BER:     %.2e\n", ber_theory);
    printf("SNR per bit:         %.1f dB\n", snr_per_bit_dB);

    /* ---- EVM ---- */
    ComplexField *ideal_syms = (ComplexField*)malloc(
        (size_t)N_rx * sizeof(ComplexField));
    for (int i = 0; i < N_rx && i < N_symbols; i++) {
        int tx_I = bits[2*i];
        int tx_Q = bits[2*i+1];
        double a = 1.0 / sqrt(2.0);
        ideal_syms[i] = (tx_I ? -a : a) + I * (tx_Q ? -a : a);
    }
    double evm = evm_rms_percent(rx_symbols, ideal_syms,
                                  N_rx < N_symbols ? N_rx : N_symbols);
    printf("EVM (RMS):           %.2f %%\n", evm);

    /* Cleanup */
    free(bits);
    free(rrc_taps);
    free(noisy);
    free(rx_symbols);
    free(ideal_syms);
    optical_signal_free(sig);
    modulation_spec_free(spec);

    printf("\n============================================\n");
    printf("  Coherent QPSK demo complete.\n");
    printf("============================================\n\n");

    return 0;
}

/* Local helper */
static double complex_sqnorm(ComplexField z) {
    return creal(z) * creal(z) + cimag(z) * cimag(z);
}
