/**
 * example_ofdm_vlc.c — DCO-OFDM / ACO-OFDM VLC Transceiver
 *
 * Demonstrates optical OFDM for VLC:
 *   1. DCO-OFDM with DC bias
 *   2. ACO-OFDM with zero-clipping
 *   3. BER comparison vs modulation order
 *
 * L6: Complete OFDM-VLC link — the standard approach for
 *     high-speed (>100 Mbps) visible light communication.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "vlc_common.h"
#include "vlc_ofdm.h"
#include "vlc_modulation.h"

#define N_FFT 64
#define CP_LEN 16

int main(void)
{
    printf("=== OFDM-VLC Transceiver Demo ===\n\n");

    /* DCO-OFDM with 4-QAM */
    printf("--- DCO-OFDM (4-QAM, N=%d, CP=%d) ---\n", N_FFT, CP_LEN);
    {
        vlc_ofdm_config_t ofdm;
        vlc_ofdm_init(&ofdm, N_FFT, CP_LEN, 4, 10.0e6);
        printf("  Subcarriers: %d total, %d data, %d pilots\n",
               ofdm.num_subcarriers, ofdm.num_data_carriers,
               ofdm.num_pilot_carriers);
        printf("  Sampling rate: %.1f MHz\n", ofdm.sampling_rate / 1e6);
        printf("  Subcarrier spacing: %.1f kHz\n",
               ofdm.subcarrier_spacing / 1e3);
        printf("  DC bias: %.2f\n", ofdm.dc_bias);

        int bits_per_sym = ofdm.num_data_carriers * 2; /* 4-QAM = 2 bits */
        int n_symbols = 10;
        int n_bits = bits_per_sym * n_symbols;

        uint8_t *tx_bits = (uint8_t *)calloc((size_t)n_bits, sizeof(uint8_t));
        uint8_t *rx_bits = (uint8_t *)calloc((size_t)n_bits, sizeof(uint8_t));
        if (!tx_bits || !rx_bits) {
            fprintf(stderr, "Memory error\n"); return 1;
        }

        uint8_t seed = 0x2A;
        vlc_prbs7_generate(&seed, n_bits, tx_bits);

        int sym_len = ofdm.num_subcarriers + ofdm.cp_length;
        double *tx_sig = (double *)calloc((size_t)(sym_len * n_symbols), sizeof(double));
        if (!tx_sig) { free(tx_bits); free(rx_bits); return 1; }

        /* Modulate */
        int n_sym;
        vlc_dco_ofdm_modulate(&ofdm, tx_bits, n_bits, tx_sig, &n_sym);
        printf("  Generated %d OFDM symbols (%d samples)\n",
               n_sym, n_sym * sym_len);

        /* Simple AWGN with SNR */
        double snr_target = 20.0; /* dB */
        double signal_pwr = 0.0;
        for (int i = 0; i < n_sym * sym_len; i++)
            signal_pwr += tx_sig[i] * tx_sig[i];
        signal_pwr /= (n_sym * sym_len);
        double noise_std = sqrt(signal_pwr / vlc_db2lin(snr_target));

        /* Add noise */
        uint32_t lcg = 99999u;
        double *rx_sig = (double *)calloc((size_t)(sym_len * n_symbols), sizeof(double));
        if (!rx_sig) { free(tx_bits); free(rx_bits); free(tx_sig); return 1; }
        memcpy(rx_sig, tx_sig, (size_t)(n_sym * sym_len) * sizeof(double));
        for (int i = 0; i < n_sym * sym_len; i++) {
            lcg = lcg * 1103515245u + 12345u;
            double u1 = (double)(lcg & 0x7FFFFFFFu) / 2147483648.0;
            lcg = lcg * 1103515245u + 12345u;
            double u2 = (double)(lcg & 0x7FFFFFFFu) / 2147483648.0;
            rx_sig[i] += noise_std * sqrt(-2.0 * log(u1 + 1e-12))
                         * cos(2.0 * M_PI * u2);
        }

        /* Demodulate */
        int n_rx_bits;
        vlc_dco_ofdm_demodulate(&ofdm, rx_sig, n_sym * sym_len,
                                 rx_bits, &n_rx_bits);
        printf("  Demodulated %d bits\n", n_rx_bits);

        long errors = vlc_count_bit_errors(tx_bits, rx_bits,
                                            n_rx_bits < n_bits ? n_rx_bits : n_bits);
        printf("  BER = %.2e (at SNR=%.0f dB, 4-QAM DCO-OFDM)\n",
               (double)errors / n_bits, snr_target);

        free(tx_bits); free(rx_bits); free(tx_sig); free(rx_sig);
    }

    /* ACO-OFDM comparison */
    printf("\n--- ACO-OFDM vs DCO-OFDM at 20 dB SNR ---\n");
    {
        int mod_orders[] = {4, 16};
        for (int m = 0; m < 2; m++) {
            int M = mod_orders[m];
            int bps = (int)log2((double)M);

            printf("  %d-QAM:\n", M);

            /* ACO-OFDM */
            vlc_ofdm_config_t aco;
            vlc_ofdm_init(&aco, N_FFT, CP_LEN, M, 10.0e6);
            /* ACO uses only odd subcarriers: N/4 data carriers */
            int aco_bps = (aco.num_subcarriers / 4) * bps;
            int n_sym = 20;
            int aco_nbits = aco_bps * n_sym;

            uint8_t *tx_b = (uint8_t *)calloc((size_t)aco_nbits, sizeof(uint8_t));
            uint8_t *rx_b = (uint8_t *)calloc((size_t)aco_nbits, sizeof(uint8_t));
            int sym_len = aco.num_subcarriers + aco.cp_length;
            double *tx_s = (double *)calloc((size_t)(sym_len * n_sym), sizeof(double));
            double *rx_s = (double *)calloc((size_t)(sym_len * n_sym), sizeof(double));
            if (!tx_b || !rx_b || !tx_s || !rx_s) {
                fprintf(stderr, "Memory error\n"); return 1;
            }

            uint8_t seed_a = (uint8_t)(0x10 + m);
            vlc_prbs7_generate(&seed_a, aco_nbits, tx_b);

            int ns;
            vlc_aco_ofdm_modulate(&aco, tx_b, aco_nbits, tx_s, &ns);
            memcpy(rx_s, tx_s, (size_t)(ns * sym_len) * sizeof(double));

            double sig_pwr = 0.0;
            for (int i = 0; i < ns * sym_len; i++) sig_pwr += tx_s[i] * tx_s[i];
            sig_pwr /= (ns * sym_len);
            double n_std = sqrt(sig_pwr / vlc_db2lin(20.0));

            uint32_t lcg = 77777u;
            for (int i = 0; i < ns * sym_len; i++) {
                lcg = lcg * 1103515245u + 12345u;
                double u1 = (double)(lcg & 0x7FFFFFFFu) / 2147483648.0;
                lcg = lcg * 1103515245u + 12345u;
                double u2 = (double)(lcg & 0x7FFFFFFFu) / 2147483648.0;
                rx_s[i] += n_std * sqrt(-2.0 * log(u1 + 1e-12))
                           * cos(2.0 * M_PI * u2);
            }

            int nr;
            vlc_aco_ofdm_demodulate(&aco, rx_s, ns * sym_len, rx_b, &nr);
            long err = vlc_count_bit_errors(tx_b, rx_b, nr < aco_nbits ? nr : aco_nbits);
            printf("    ACO-OFDM: BER=%.2e (%d data carriers)\n",
                   (double)err / aco_nbits, aco.num_subcarriers / 4);

            /* Compare with DCO */
            vlc_ofdm_config_t dco;
            vlc_ofdm_init(&dco, N_FFT, CP_LEN, M, 10.0e6);
            int dco_bps = dco.num_data_carriers * bps;
            int dco_nbits = dco_bps * n_sym;

            uint8_t *tx_b2 = (uint8_t *)calloc((size_t)dco_nbits, sizeof(uint8_t));
            uint8_t *rx_b2 = (uint8_t *)calloc((size_t)dco_nbits, sizeof(uint8_t));
            double *tx_s2 = (double *)calloc((size_t)(sym_len * n_sym), sizeof(double));
            double *rx_s2 = (double *)calloc((size_t)(sym_len * n_sym), sizeof(double));
            if (!tx_b2 || !rx_b2 || !tx_s2 || !rx_s2) {
                fprintf(stderr, "Memory error\n");
                free(tx_b); free(rx_b); free(tx_s); free(rx_s);
                return 1;
            }

            uint8_t seed_d = (uint8_t)(0x20 + m);
            vlc_prbs7_generate(&seed_d, dco_nbits, tx_b2);
            vlc_dco_ofdm_modulate(&dco, tx_b2, dco_nbits, tx_s2, &ns);
            memcpy(rx_s2, tx_s2, (size_t)(ns * sym_len) * sizeof(double));
            sig_pwr = 0.0;
            for (int i = 0; i < ns * sym_len; i++) sig_pwr += tx_s2[i] * tx_s2[i];
            sig_pwr /= (ns * sym_len);
            n_std = sqrt(sig_pwr / vlc_db2lin(20.0));

            lcg = 88888u;
            for (int i = 0; i < ns * sym_len; i++) {
                lcg = lcg * 1103515245u + 12345u;
                double u1 = (double)(lcg & 0x7FFFFFFFu) / 2147483648.0;
                lcg = lcg * 1103515245u + 12345u;
                double u2 = (double)(lcg & 0x7FFFFFFFu) / 2147483648.0;
                rx_s2[i] += n_std * sqrt(-2.0 * log(u1 + 1e-12))
                            * cos(2.0 * M_PI * u2);
            }
            vlc_dco_ofdm_demodulate(&dco, rx_s2, ns * sym_len, rx_b2, &nr);
            long err2 = vlc_count_bit_errors(tx_b2, rx_b2, nr < dco_nbits ? nr : dco_nbits);
            printf("    DCO-OFDM: BER=%.2e (%d data carriers)\n",
                   (double)err2 / dco_nbits, dco.num_data_carriers);

            free(tx_b); free(rx_b); free(tx_s); free(rx_s);
            free(tx_b2); free(rx_b2); free(tx_s2); free(rx_s2);
        }
    }

    printf("\nDone.\n");
    return 0;
}
