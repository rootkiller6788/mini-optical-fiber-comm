/**
 * ex2_wdm_link_budget.c — WDM Link Budget & System Design Demo
 *
 * Demonstrates the design of a wavelength-division multiplexed (WDM)
 * optical communication system for metro and long-haul applications.
 *
 * Computes:
 *   1. Link power budget for 80-km amplified spans
 *   2. OSNR evolution over multiple spans
 *   3. Nonlinear interference penalty using GN model
 *   4. Maximum system reach for given BER target
 *   5. Capacity vs distance tradeoff
 *
 * Reference: Agrawal, "Fiber-Optic Communication Systems" (5th Ed), Ch. 9
 *            Ramaswami et al., "Optical Networks" (3rd Ed), Ch. 5
 *
 * L6 (Canonical Problem): WDM link design
 * L7 (Applications): Metro WDM system with real-world parameters
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

#include "../include/fiber_types.h"
#include "../include/fiber_types.h"
#include "../include/fiber_system.h"
#include "../include/fiber_nonlinear.h"
#include "../include/fiber_components.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void)
{
    printf("\n============================================\n");
    printf("  Example 2: WDM Link Budget Analysis\n");
    printf("============================================\n\n");

    /* ---- System Parameters ---- */
    double span_length_km  = 80.0;
    double alpha_dB_km     = 0.22;      /* SMF-28 at 1550 nm */
    double D_ps_nm_km      = 17.0;
    double gamma_W_km      = 1.3;

    int    N_spans         = 8;         /* 8×80 = 640 km */
    double P_launch_dBm    = 0.0;       /* Per channel */
    double NF_dB           = 5.0;       /* EDFA noise figure */
    int    N_channels      = 80;        /* C-band, 50 GHz grid */
    double spacing_GHz     = 50.0;

    double target_ber      = 1e-3;      /* Pre-FEC BER */

    /* ---- Attenuation-Limited Reach ---- */
    double P_rx_sens = -28.0;  /* dBm, typical for 100G DP-QPSK */
    double margin_dB = 3.0;
    double atten_reach = attenuation_limited_reach(P_launch_dBm,
                                                    P_rx_sens, margin_dB,
                                                    alpha_dB_km);
    printf("Attenuation-limited reach: %.0f km\n", atten_reach);

    /* ---- Dispersion-Limited Reach (coherent) ---- */
    double disp_reach = dispersion_limited_reach_coherent(32.0,  /* 32 GBd */
                                                            D_ps_nm_km, 1550.0);
    printf("Dispersion-limited reach:  %.0f km\n", disp_reach);

    /* ---- Nonlinear-Limited Reach ---- */
    double nl_reach = nonlinear_limited_reach(gamma_W_km,
                                               P_launch_dBm, N_channels);
    printf("Nonlinear-limited reach:   %.0f km\n\n", nl_reach);

    /* ---- Per-Span OSNR Analysis ---- */
    double loss_per_span = alpha_dB_km * span_length_km;
    printf("Span loss: %.1f dB\n", loss_per_span);

    /* OSNR after first span (P_sig = P_launch - span_loss at EDFA input) */
    /* Actually EDFA is after the span, so input to EDFA = P_launch - loss */
    double P_sig_at_edfa = P_launch_dBm - loss_per_span;

    for (int n = 1; n <= N_spans; n++) {
        double osnr = osnr_after_N_amplifiers(P_sig_at_edfa, NF_dB,
                                               (double)n, 0.0,
                                               193.1, 0.1);
        printf("  After %d span(s): OSNR = %.1f dB", n, osnr);

        /* Check against required OSNR */
        double osnr_req = required_osnr_for_ber(MOD_DP_QPSK, target_ber);
        FECSpec fec = fec_sd_20pct_spec();
        double osnr_req_fec = fec_required_osnr(osnr_req, &fec);

        if (osnr >= osnr_req_fec) {
            printf("  ✓ (margin: %.1f dB)\n", osnr - osnr_req_fec);
        } else {
            printf("  ✗ (need %.1f dB)\n", osnr_req_fec);
        }
    }

    /* ---- Optimum Launch Power ---- */
    double P_opt = optimum_launch_power_dBm((double)N_spans, alpha_dB_km,
                                              span_length_km, gamma_W_km,
                                              NF_dB, N_channels, spacing_GHz);
    printf("\nOptimum launch power per channel: %.1f dBm\n", P_opt);

    /* ---- WDM Capacity ---- */
    WDMSystem *sys = wdm_system_alloc(191.0, 196.1, 50.0);
    if (sys) {
        double cap_4  = wdm_total_capacity_Tbps(sys, 4.0);   /* DP-QPSK */
        double cap_8  = wdm_total_capacity_Tbps(sys, 8.0);   /* DP-16QAM */
        double cap_12 = wdm_total_capacity_Tbps(sys, 12.0);  /* DP-64QAM */

        printf("\nC-band capacity (50 GHz grid, %d channels):\n", sys->N_ch);
        printf("  DP-QPSK   (4 bps/Hz):  %.1f Tbps\n", cap_4);
        printf("  DP-16QAM  (8 bps/Hz):  %.1f Tbps\n", cap_8);
        printf("  DP-64QAM (12 bps/Hz):  %.1f Tbps\n", cap_12);

        /* Capacity × Distance product */
        double cd_qpsk = capacity_distance_product_Tbps_km(cap_4, 640.0);
        printf("\nCapacity-Distance product (DP-QPSK, 640 km): %.0f Tbps·km\n",
               cd_qpsk);

        wdm_system_free(sys);
    }

    /* ---- Nonlinear Interference ---- */
    double alpha_lin = alpha_dB_km / 4.342944819;
    double P_ch_W = pow(10.0, P_launch_dBm/10.0) * 1e-3;
    double P_nli = wdm_nli_power(gamma_W_km, alpha_lin, span_length_km,
                                  N_channels, P_ch_W, spacing_GHz);
    double snr_nli = nonlinear_snr(P_ch_W, P_nli);
    printf("\nNLI power: %.2e W, SNR_NLI: %.1f dB\n",
           P_nli, 10.0 * log10(snr_nli));

    printf("\n============================================\n");
    printf("  WDM link budget analysis complete.\n");
    printf("============================================\n\n");

    return 0;
}
