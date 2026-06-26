/**
 * ex2_dwdm_cband.c — 40-Channel DWDM C-Band System Design (L6, L7)
 *
 * Demonstrates DWDM system design in the C-band (1530-1565 nm) with
 * 100 GHz channel spacing per ITU-T G.694.1. This is the industry
 * standard for long-haul and metro DWDM networks.
 *
 * This example:
 *   1. Generates 40 DWDM channels on the ITU-T grid
 *   2. Computes the link budget for a 10-span amplified system
 *   3. Evaluates OSNR, BER, and Q-factor
 *   4. Estimates nonlinear penalties (FWM, SRS, SPM)
 *   5. Calculates maximum reach
 *
 * The C-band is the primary DWDM band because:
 *   - Lowest fiber attenuation (~0.20 dB/km @ 1550 nm)
 *   - EDFA amplification available (1530-1565 nm)
 *   - Mature component ecosystem
 *
 * References:
 *   - ITU-T G.694.1 (DWDM frequency grid)
 *   - ITU-T G.692 (Multichannel optical interfaces)
 *   - Agrawal, "Fiber-Optic Communication Systems", Ch. 8-9
 */

#include <stdio.h>
#include <math.h>
#include "wdm_types.h"
#include "wdm_link_budget.h"
#include "wdm_mux_demux.h"

int main(void)
{
    printf("=== 40-Channel DWDM C-Band System Design ===\n\n");

    /* ---- DWDM Channel Grid (ITU-T G.694.1, 100 GHz) ---- */
    printf("DWDM Channel Grid (100 GHz spacing, C-band):\n");
    printf("  Anchor frequency: 193.10 THz (1552.52 nm)\n");
    printf("  Grid spacing:     100 GHz\n");
    printf("  Number of channels: 40\n\n");

    int start_ch = -20;  /* 191.10 THz → 1569.59 nm (lower C-band edge) */
    int end_ch   =  19;   /* 195.00 THz → 1537.40 nm (upper C-band edge) */
    int num_ch   = end_ch - start_ch + 1; /* 40 channels */
    double spacing_thz = 0.100; /* 100 GHz */

    printf("  %4s | %10s | %12s | %10s\n", "n", "f (THz)", "λ (nm)", "λ (nm)");
    printf("  -----+------------+--------------+----------\n");

    for (int n = start_ch; n <= end_ch; n++) {
        double f = wdm_itu_dwdm_channel_freq(n, spacing_thz);
        double wl = wdm_freq_to_wavelength(f);
        printf("  %4d | %10.3f | %12.3f |\n", n, f, wl);
    }

    /* ---- Link Budget ---- */
    printf("\n--- DWDM Link Budget ---\n");

    wdm_system_config_t config = {
        .system_type          = WDM_TYPE_DWDM,
        .total_channels       = num_ch,
        .channel_spacing_ghz  = 100.0,
        .bit_rate_gbps        = 10.0,
        .fiber_length_km      = 800.0,
        .num_spans            = 10,
        .span_length_km       = 80.0,
        .fiber_loss_db_per_km = 0.20,    /* C-band lowest loss */
        .dispersion_ps_nm_km  = 17.0,     /* standard SMF */
        .nonlinear_coeff_w_km = 1.3,      /* standard SMF γ */
        .amplifier_nf_db      = 5.0,
        .amplifier_gain_db    = 16.0,     /* 80 km × 0.20 dB/km */
        .system_margin_db     = 3.0,
        .max_power_per_ch_dbm = 0.0,
        .min_recv_power_dbm   = -24.0
    };

    wdm_link_budget_t budget;
    int ret = wdm_compute_link_budget(&config, &budget);
    if (ret != WDM_OK) {
        printf("  ERROR: Link budget computation failed (code %d)\n", ret);
        return 1;
    }

    printf("  Spans:              %d × %.0f km = %.0f km total\n",
           config.num_spans, config.span_length_km, config.fiber_length_km);
    printf("  Span loss:          %.1f dB\n",
           config.span_length_km * config.fiber_loss_db_per_km);
    printf("  Total loss:         %.1f dB\n", budget.total_loss_db);
    printf("  Total gain:         %.1f dB\n", budget.total_gain_db);
    printf("  Rx power per ch:    %.1f dBm\n", budget.received_power_dbm);
    printf("  End-to-end OSNR:    %.1f dB (0.1 nm ref)\n", budget.osnr_db);
    printf("  Q-factor:           %.1f dB\n", budget.q_factor_db);
    printf("  BER estimate:       %.2e\n", budget.ber_estimate);
    printf("  Power margin:       %.1f dB\n", budget.power_margin_db);
    printf("  Max reach:          %.0f km\n", budget.max_reach_km);
    printf("  Feasible:           %s\n", budget.feasible ? "YES" : "NO");

    /* ---- OSNR per Channel Variation ---- */
    printf("\n--- OSNR vs. Channel (Nonlinear Effects) ---\n");

    /* FWM penalty is strongest for closely-spaced channels at low dispersion.
     * In standard SMF (D=17 ps/nm·km), FWM is relatively weak.
     * In NZDSF (D=4 ps/nm·km), FWM can be severe. */
    double fwm_pen = wdm_fwm_penalty(
        0.0, num_ch, 100.0,
        config.span_length_km, config.fiber_loss_db_per_km,
        17.0, 1550.0, 80.0, 2.6e-20);
    printf("  FWM penalty (SMF, D=17):   %.2f dB\n", fwm_pen);

    fwm_pen = wdm_fwm_penalty(
        0.0, num_ch, 50.0,
        config.span_length_km, config.fiber_loss_db_per_km,
        4.0, 1550.0, 50.0, 2.6e-20);
    printf("  FWM penalty (NZDSF, D=4):  %.2f dB\n", fwm_pen);

    /* SRS tilt for 40 channels */
    double srs_tilt = wdm_srs_tilt(
        10.0 * log10(num_ch), /* total power ~ P_ch + 10*log10(40) */
        num_ch, 100.0,
        config.span_length_km, config.fiber_loss_db_per_km, 80.0);
    printf("  SRS tilt (40 ch):          %.2f dB\n", srs_tilt);

    /* ---- Modulation Format Analysis ---- */
    printf("\n--- Required OSNR vs. Modulation Format (BER=1e-3) ---\n");
    const char *mod_names[] = {"OOK", "DPSK", "QPSK", "16-QAM"};

    for (int m = 0; m < 4; m++) {
        double osnr_req = wdm_required_osnr(1e-3, m, 10.0, 12.5);
        printf("  %-6s: %.1f dB required OSNR", mod_names[m], osnr_req);
        if (osnr_req <= budget.osnr_db) {
            printf("  ✓ (%.1f dB margin)\n", budget.osnr_db - osnr_req);
        } else {
            printf("  ✗ (%.1f dB shortfall)\n", osnr_req - budget.osnr_db);
        }
    }

    printf("\nDWDM C-band design complete.\n");
    return 0;
}
