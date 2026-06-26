/**
 * @file example_coherent_qpsk.c
 * @brief End-to-end coherent QPSK simulation with full impairment model
 *
 * This example demonstrates a complete coherent optical QPSK system
 * using the mini-coherent-detection library. It simulates:
 *
 *   1. QPSK symbol generation
 *   2. Laser phase noise (Tx + LO combined linewidth)
 *   3. Frequency offset (LO detuning)
 *   4. IQ imbalance in the 90° optical hybrid
 *   5. AWGN at specified SNR
 *   6. Hard-decision demapping and BER counting
 *
 * This is the canonical L6 problem for coherent detection:
 * evaluating BER performance vs SNR for QPSK modulation.
 *
 * Run:
 *   ./build/example_coherent_qpsk
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include "coherent_detection.h"
#include "coherent_constellation.h"
#include "phase_estimation.h"
#include "iq_imbalance.h"
#include "frequency_recovery.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void)
{
    printf("╔══════════════════════════════════════════════════╗\n");
    printf("║   Coherent QPSK System Simulation                ║\n");
    printf("║   with Phase Noise, IQ Imbalance & Freq Offset   ║\n");
    printf("╚══════════════════════════════════════════════════╝\n\n");

    /* System parameters */
    const double symb_rate     = 32.0e9;   /* 32 GBaud */
    const double linewidth     = 100.0e3;  /* 100 kHz combined linewidth */
    const double freq_offset   = 200.0e6;  /* 200 MHz LO detuning */
    const double gain_imb      = 1.05;     /* 5% gain imbalance (0.42 dB) */
    const double phase_imb_rad = 3.0 * M_PI / 180.0; /* 3° phase error */
    const size_t n_symbols     = 100000;
    const double snr_db_start  = 0.0;
    const double snr_db_step   = 1.0;
    const int    snr_points    = 16;

    printf("System Parameters:\n");
    printf("  Symbol rate:      %.1f GBaud\n", symb_rate / 1e9);
    printf("  Combined linewidth: %.0f kHz\n", linewidth / 1e3);
    printf("  Freq offset:      %.0f MHz\n", freq_offset / 1e6);
    printf("  IQ gain imbalance: %.2f (%.2f dB)\n",
           gain_imb, 20.0 * log10(gain_imb));
    printf("  IQ phase error:   %.1f°\n", phase_imb_rad * 180.0 / M_PI);
    printf("  Symbols simulated: %zu per SNR point\n\n", n_symbols);

    printf("┌──────────┬───────────────┬───────────────┬──────────────┐\n");
    printf("│ SNR (dB) │ BER (measured)│ BER (theory)  │   EVM (%%)    │\n");
    printf("├──────────┼───────────────┼───────────────┼──────────────┤\n");

    for (int snr_idx = 0; snr_idx < snr_points; snr_idx++) {
        double snr_db = snr_db_start + snr_idx * snr_db_step;
        double ber_measured, evm_percent;

        int ret = simulate_qam_coherent(
            MOD_QPSK, n_symbols, snr_db,
            linewidth, symb_rate, freq_offset,
            gain_imb, phase_imb_rad,
            &ber_measured, &evm_percent);

        if (ret != 0) {
            printf("  Simulation error at SNR = %.1f dB\n", snr_db);
            continue;
        }

        double snr_linear = pow(10.0, snr_db / 10.0);
        double ber_theory = ber_qpsk_coherent(snr_linear);

        printf("│ %7.1f  │  %10.2e   │  %10.2e   │  %9.2f    │\n",
               snr_db, ber_measured, ber_theory, evm_percent);
    }

    printf("└──────────┴───────────────┴───────────────┴──────────────┘\n\n");

    /* Quick comparison */
    printf("Typical commercial requirements for DP-QPSK at 100 Gb/s:\n");
    printf("  Pre-FEC BER target: 2.0e-2 (for 7%% HD-FEC)\n");
    printf("  Required OSNR:      ~11.5 dB (0.1 nm, back-to-back)\n");
    printf("  OSNR margin:        3-5 dB for field deployment\n\n");

    printf("Reference: Kikuchi, K. (2016). Fundamentals of Coherent\n");
    printf("Optical Fiber Communications. Academic Press.\n");

    return 0;
}
