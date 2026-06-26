/**
 * example_ook_link.c — End-to-End OOK VLC Link Simulation
 *
 * Demonstrates a complete VLC link:
 *   TX (white phosphor LED) → LOS Channel → RX (PIN PD) → BER
 *
 * L6: Canonical VLC link problem — BER vs distance.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "vlc_common.h"
#include "vlc_channel.h"
#include "vlc_led.h"
#include "vlc_modulation.h"

int main(void)
{
    printf("=== VLC OOK Link Simulation ===\n\n");

    /* Setup TX (white phosphor LED on ceiling) */
    vlc_tx_t tx;
    vlc_led_init(&tx, VLC_TX_LED_WHITE_PHOSPHOR);
    printf("TX: P_t=%.1f mW, Phi_1/2=%.0f deg, BW=%.1f MHz\n",
           tx.radiant_power * 1000.0,
           tx.semi_angle * 180.0 / M_PI,
           tx.bandwidth_3db / 1e6);

    /* Setup RX (PIN PD on desk) */
    vlc_rx_t rx;
    vlc_rx_init(&rx, VLC_RX_PIN_PD);
    printf("RX: R=%.2f A/W, A=%.2f cm^2, FOV=%.0f deg\n",
           rx.responsivity,
           rx.active_area * 10000.0,
           rx.fov_half_angle * 180.0 / M_PI);

    /* Geometry: TX on ceiling (z=3m), RX on desk (z=0.8m) */
    vlc_pose_t tx_pose = {0.0, 0.0, 3.0, 0.0, 0.0, 0.0};
    vlc_pose_t rx_pose = {0.0, 0.0, 0.8, 0.0, 0.0, rx.active_area};

    /* Sweep receiver horizontal distance */
    printf("\n--- BER vs Lateral Distance ---\n");
    printf("  Dist(m)  H(0)(dB)  SNR(dB)   BER\n");
    printf("  -------  --------  -------   ---\n");

    double distances[] = {0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0};
    for (int i = 0; i < 7; i++) {
        rx_pose.x = distances[i];
        double H0 = vlc_channel_los_gain(&tx, &rx, &tx_pose, &rx_pose);

        double p_rx = H0 * tx.radiant_power;
        double noise_bw = tx.bandwidth_3db;
        double shot_var, thermal_var;
        vlc_rx_total_noise(&rx, p_rx, noise_bw, 300.0, &shot_var, &thermal_var);
        double snr_elec = vlc_snr_electrical(rx.responsivity, p_rx,
                                               shot_var, thermal_var);
        double ber_theory = vlc_ber_ook_awgn(snr_elec);

        printf("  %6.2f   %7.1f  %7.1f  %6.1e\n",
               distances[i],
               vlc_path_loss_db(H0),
               vlc_lin2db(snr_elec),
               ber_theory);
    }

    /* Monte Carlo BER simulation at 1.5m */
    printf("\n--- Monte Carlo BER Simulation (d=1.5m) ---\n");
    rx_pose.x = 1.5;
    double H0 = vlc_channel_los_gain(&tx, &rx, &tx_pose, &rx_pose);
    double p_rx = H0 * tx.radiant_power;
    double noise_bw = tx.bandwidth_3db;
    double shot_var, thermal_var;
    vlc_rx_total_noise(&rx, p_rx, noise_bw, 300.0, &shot_var, &thermal_var);
    double noise_std = sqrt(shot_var + thermal_var) / rx.responsivity;

    int n_bits = 100000;
    uint8_t *tx_bits = (uint8_t *)calloc((size_t)n_bits, sizeof(uint8_t));
    uint8_t *rx_bits = (uint8_t *)calloc((size_t)n_bits, sizeof(uint8_t));
    double  *sig     = (double *)calloc((size_t)n_bits, sizeof(double));
    if (!tx_bits || !rx_bits || !sig) {
        fprintf(stderr, "Memory allocation failed\n");
        return 1;
    }

    uint8_t seed = 0x3F;
    vlc_prbs7_generate(&seed, n_bits, tx_bits);
    vlc_ook_modulate(tx_bits, n_bits, sig, 1.0, 0.1);

    /* Simple AWGN model (no LED nonlinearity for clean BER comparison) */
    uint32_t lcg = 12345u;
    for (int i = 0; i < n_bits; i++) {
        sig[i] *= H0;
        lcg = lcg * 1103515245u + 12345u;
        double u1 = (double)(lcg & 0x7FFFFFFFu) / 2147483648.0;
        lcg = lcg * 1103515245u + 12345u;
        double u2 = (double)(lcg & 0x7FFFFFFFu) / 2147483648.0;
        double noise = sqrt(-2.0 * log(u1 + 1e-12)) * cos(2.0 * M_PI * u2) * noise_std;
        sig[i] += noise / (rx.responsivity * p_rx + 1e-30);
    }

    vlc_ook_demodulate(sig, n_bits, rx_bits, 0.0);
    long errors = vlc_count_bit_errors(tx_bits, rx_bits, n_bits);

    double snr_elec = vlc_snr_electrical(rx.responsivity, p_rx,
                                          shot_var, thermal_var);
    printf("  SNR = %.1f dB\n", vlc_lin2db(snr_elec));
    printf("  Bits: %d, Errors: %ld, BER = %.2e\n", n_bits, errors, (double)errors / n_bits);
    printf("  Theoretical BER = %.2e\n", vlc_ber_ook_awgn(snr_elec));

    /* Link budget summary */
    printf("\n--- Link Budget ---\n");
    printf("  TX power:     %.1f dBm\n", 10.0 * log10(tx.radiant_power * 1000.0));
    printf("  Channel loss: %.1f dB\n", vlc_path_loss_db(H0));
    printf("  RX power:     %.1f dBm\n", 10.0 * log10(p_rx * 1000.0));
    double p_sens = vlc_rx_sensitivity(&rx, noise_bw, 1e-3, 300.0);
    printf("  Sensitivity:  %.1f dBm (BER=1e-3)\n", 10.0 * log10(p_sens * 1000.0));
    printf("  Margin:       %.1f dB\n", 10.0 * log10(p_rx / p_sens));

    free(tx_bits); free(rx_bits); free(sig);
    printf("\nDone.\n");
    return 0;
}
