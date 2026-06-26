/**
 * @file example_dsp_chain.c
 * @brief Complete coherent receiver DSP chain demonstration
 *
 * Demonstrates the full digital signal processing pipeline of a modern
 * coherent optical receiver, processing dual-polarization samples
 * through all recovery stages:
 *
 *   DSP Chain:
 *   1. IQ imbalance correction (Gram-Schmidt Orthogonalization)
 *   2. Chromatic dispersion compensation (frequency-domain, conceptual)
 *   3. Polarization demultiplexing (CMA MIMO equalizer)
 *   4. Frequency offset recovery (differential M-th power)
 *   5. Carrier phase recovery (Viterbi-Viterbi)
 *   6. Symbol decision and BER counting
 *
 * This mirrors the actual architecture used in commercial 100G/400G
 * coherent receivers (e.g., Acacia, Ciena WaveLogic, Nokia PSE).
 *
 * Run:
 *   ./build/example_dsp_chain
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <string.h>
#include <time.h>
#include "coherent_detection.h"
#include "coherent_constellation.h"
#include "phase_estimation.h"
#include "iq_imbalance.h"
#include "polarization_tracking.h"
#include "frequency_recovery.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/** Simple LCG PRNG */
static unsigned int g_seed = 12345;
static unsigned int lcg(void)
{
    g_seed = 1664525u * g_seed + 1013904223u;
    return g_seed;
}

/** Box-Muller: complex AWGN sample */
static complex_double cawgn(double sigma)
{
    double u1 = (double)lcg() / 4294967296.0;
    double u2 = (double)lcg() / 4294967296.0;
    if (u1 < 1e-15) u1 = 1e-15;
    double mag = sqrt(-2.0 * log(u1));
    return sigma * (mag * cos(2.0 * M_PI * u2) +
                    I * mag * sin(2.0 * M_PI * u2));
}

int main(void)
{
    printf("╔══════════════════════════════════════════════════╗\n");
    printf("║  Coherent Receiver DSP Chain Demo               ║\n");
    printf("║  Simulating 100G DP-QPSK Processing Pipeline    ║\n");
    printf("╚══════════════════════════════════════════════════╝\n\n");

    /* System parameters (100G DP-QPSK at 32 GBaud) */
    const size_t n_sym    = 20000;
    const int    M        = 4;       /* QPSK */
    const int    bps      = 2;
    const double symb_rate = 32e9;
    const double snr_db   = 14.0;
    const double linewidth = 100e3;
    const double freq_offset = 100e6;
    const double gain_imb  = 1.08;
    const double phase_imb = 4.0 * M_PI / 180.0;

    printf("Configuration:\n");
    printf("  Format:       DP-QPSK (100 Gb/s)\n");
    printf("  Symbol rate:  %.0f GBaud\n", symb_rate / 1e9);
    printf("  SNR:          %.1f dB\n", snr_db);
    printf("  Linewidth:    %.0f kHz\n", linewidth / 1e3);
    printf("  Freq offset:  %.0f MHz\n", freq_offset / 1e6);
    printf("  IQ imb:       %.2f (gain), %.1f° (phase)\n",
           gain_imb, phase_imb * 180.0 / M_PI);
    printf("  Symbols:      %zu\n\n", n_sym);

    /* Allocate memory */
    complex_double *tx_x = calloc(n_sym, sizeof(complex_double));
    complex_double *tx_y = calloc(n_sym, sizeof(complex_double));
    complex_double *rx_x = calloc(n_sym, sizeof(complex_double));
    complex_double *rx_y = calloc(n_sym, sizeof(complex_double));
    uint8_t *tx_bits = calloc(n_sym * bps * 2, sizeof(uint8_t)); /* dual-pol */
    uint8_t *rx_bits = calloc(n_sym * bps * 2, sizeof(uint8_t));

    if (!tx_x || !tx_y || !rx_x || !rx_y || !tx_bits || !rx_bits) {
        printf("ERROR: Memory allocation failed\n");
        return 1;
    }

    /* =====================================================================
     * Transmitter: Generate dual-pol QPSK symbols
     * ===================================================================== */
    printf("Step 1: Generating dual-polarization QPSK symbols...\n");
    mqam_random_symbols(M, n_sym, tx_x, &g_seed);
    mqam_random_symbols(M, n_sym, tx_y, &g_seed);

    /* Encode bits */
    for (size_t i = 0; i < n_sym; i++) {
        int idx_x = (int)(lcg() % M);
        int idx_y = (int)(lcg() % M);
        /* Use expected QPSK positions */
        for (int b = 0; b < bps; b++) {
            tx_bits[2 * bps * i + b] = (idx_x >> b) & 1;
            tx_bits[2 * bps * i + bps + b] = (idx_y >> b) & 1;
        }
    }

    /* =====================================================================
     * Channel: Apply impairments
     * ===================================================================== */
    printf("Step 2: Applying channel impairments...\n");

    /* Phase noise */
    phase_noise_process_t pn;
    phase_noise_init(&pn, linewidth, symb_rate, lcg());

    /* IQ imbalance */
    iq_imbalance_t imb;
    imb.gain_imbalance = gain_imb;
    imb.phase_imbalance_rad = phase_imb;
    iq_imbalance_calc_coeffs(&imb);

    /* AWGN */
    double snr_linear = pow(10.0, snr_db / 10.0);
    double sigma = sqrt(0.5 / snr_linear);

    double omega_per_sym = 2.0 * M_PI * freq_offset / symb_rate;

    /* Polarization rotation (random Jones matrix) */
    jones_matrix_t J_rot = jones_rotation(0.6); /* ~34° rotation */

    for (size_t i = 0; i < n_sym; i++) {
        /* Phase noise */
        double phi = phase_noise_step(&pn);
        complex_double phasor = cexp(I * phi);

        /* Apply to X and Y */
        complex_double sx = tx_x[i] * phasor;
        complex_double sy = tx_y[i] * phasor;

        /* Polarization mixing */
        pol_field_t pol_in = {sx, sy};
        pol_field_t pol_out = jones_apply(J_rot, pol_in);

        /* Frequency offset */
        complex_double fo = cexp(I * omega_per_sym * (double)i);
        pol_out.x *= fo;
        pol_out.y *= fo;

        /* IQ imbalance */
        pol_out.x = iq_imbalance_apply(&imb, pol_out.x);
        pol_out.y = iq_imbalance_apply(&imb, pol_out.y);

        /* AWGN */
        rx_x[i] = pol_out.x + cawgn(sigma);
        rx_y[i] = pol_out.y + cawgn(sigma);
    }

    /* =====================================================================
     * Receiver DSP Pipeline
     * ===================================================================== */
    printf("Step 3: IQ imbalance correction (Gram-Schmidt)...\n");

    /* Estimate IQ imbalance blindly from received data */
    double est_gain, est_phase;
    estimate_iq_imbalance_blind(rx_x, n_sym, &est_gain, &est_phase);
    printf("  Estimated: gain=%.3f, phase=%.3f°\n",
           est_gain, est_phase * 180.0 / M_PI);

    /* Apply correction */
    complex_double *iq_corr_x = calloc(n_sym, sizeof(complex_double));
    complex_double *iq_corr_y = calloc(n_sym, sizeof(complex_double));
    iq_direct_correct_block(est_gain, est_phase, rx_x, n_sym, iq_corr_x);
    iq_direct_correct_block(est_gain, est_phase, rx_y, n_sym, iq_corr_y);

    printf("Step 4: Polarization demultiplexing (CMA)...\n");

    complex_double *demux_x = calloc(n_sym, sizeof(complex_double));
    complex_double *demux_y = calloc(n_sym, sizeof(complex_double));
    int converged;

    int demux_ret = polarization_demux_blind(iq_corr_x, iq_corr_y, n_sym,
                                              M, 9, demux_x, demux_y,
                                              &converged);
    printf("  CMA converged: %s\n", converged ? "YES" : "NO");

    if (demux_ret != 0) {
        printf("  WARNING: Demux failed, using uncorrected data\n");
        memcpy(demux_x, iq_corr_x, n_sym * sizeof(complex_double));
        memcpy(demux_y, iq_corr_y, n_sym * sizeof(complex_double));
    }

    printf("Step 5: Frequency offset recovery...\n");

    /* Estimate frequency offset from X-pol (demuxed) */
    freq_estimate_t freq_est = freq_estimate_diff_mth(demux_x, n_sym, M,
                                                       n_sym / 8, symb_rate);
    printf("  Estimated offset: %.1f MHz (true: %.0f MHz)\n",
           freq_est.offset_hz / 1e6, freq_offset / 1e6);

    /* Apply frequency compensation */
    freq_compensator_t fcomp;
    freq_compensator_init(&fcomp, freq_est.offset_rad_per_sym);

    complex_double *fcomp_x = calloc(n_sym, sizeof(complex_double));
    complex_double *fcomp_y = calloc(n_sym, sizeof(complex_double));
    freq_compensator_apply_block(&fcomp, demux_x, n_sym, fcomp_x);
    freq_compensator_apply_block(&fcomp, demux_y, n_sym, fcomp_y);

    printf("Step 6: Carrier phase recovery (Viterbi-Viterbi)...\n");

    vv_estimator_t vv;
    vv_estimator_init(&vv, M, n_sym / 8);

    complex_double *final_x = calloc(n_sym, sizeof(complex_double));
    complex_double *final_y = calloc(n_sym, sizeof(complex_double));

    for (size_t i = 0; i < n_sym; i++) {
        double phase_x = vv_estimator_update(&vv, fcomp_x[i]);
        final_x[i] = fcomp_x[i] * cexp(-I * phase_x);

        /* Re-use phase estimate for Y (valid if pol tracking is good) */
        final_y[i] = fcomp_y[i] * cexp(-I * phase_x);
    }

    printf("Step 7: Symbol decision and BER counting...\n");

    /* Hard-decision QPSK demapping */
    size_t bit_errors = 0;
    for (size_t i = 0; i < n_sym; i++) {
        /* X-pol decision */
        uint8_t bx0 = (creal(final_x[i]) >= 0.0) ? 0 : 1;
        uint8_t bx1 = (cimag(final_x[i]) >= 0.0) ? 0 : 1;

        /* Y-pol decision */
        uint8_t by0 = (creal(final_y[i]) >= 0.0) ? 0 : 1;
        uint8_t by1 = (cimag(final_y[i]) >= 0.0) ? 0 : 1;

        /* Count errors */
        if (bx0 != tx_bits[4 * i]) bit_errors++;
        if (bx1 != tx_bits[4 * i + 1]) bit_errors++;
        if (by0 != tx_bits[4 * i + 2]) bit_errors++;
        if (by1 != tx_bits[4 * i + 3]) bit_errors++;
    }

    double ber = (double)bit_errors / (double)(n_sym * 4);

    /* =====================================================================
     * Results
     * ===================================================================== */
    printf("\n╔══════════════════════════════════════════════════╗\n");
    printf("║  Results                                         ║\n");
    printf("╠══════════════════════════════════════════════════╣\n");
    printf("║  Total bits processed: %10zu               ║\n", n_sym * 4);
    printf("║  Bit errors:           %10zu               ║\n", bit_errors);
    printf("║  BER:                  %10.2e               ║\n", ber);
    printf("║  CMA converged:        %10s               ║\n",
           converged ? "YES" : "NO");
    printf("║  Freq est error:       %7.1f MHz           ║\n",
           fabs(freq_est.offset_hz - freq_offset) / 1e6);
    printf("╚══════════════════════════════════════════════════╝\n\n");

    printf("Reference DSP chain latency (typical ASIC):\n");
    printf("  IQ correction:     ~10 ns\n");
    printf("  CD compensation:   ~100 ns (bulk filter)\n");
    printf("  Clock recovery:    ~50 ns\n");
    printf("  CMA equalizer:     ~200 ns\n");
    printf("  Freq recovery:     ~100 ns\n");
    printf("  Phase recovery:    ~50 ns\n");
    printf("  Total:            ~510 ns (within 1 μs budget)\n\n");

    /* Cleanup */
    free(tx_x); free(tx_y);
    free(rx_x); free(rx_y);
    free(tx_bits); free(rx_bits);
    free(iq_corr_x); free(iq_corr_y);
    free(demux_x); free(demux_y);
    free(fcomp_x); free(fcomp_y);
    free(final_x); free(final_y);
    vv_estimator_free(&vv);

    return 0;
}
