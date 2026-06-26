/**
 * ex3_awg_router.c — Arrayed Waveguide Grating Router Design (L6, L7)
 *
 * Demonstrates AWG design for a 40-channel DWDM demultiplexer in the
 * C-band. The AWG is the core wavelength routing component in DWDM
 * networks, functioning as a phased-array antenna in the optical domain.
 *
 * This example:
 *   1. Designs an AWG for 40 channels at 100 GHz spacing
 *   2. Computes the FSR, channel spacing, and insertion loss
 *   3. Simulates the spectral response for three output ports
 *   4. Analyzes phase-error crosstalk with Monte Carlo method
 *   5. Computes temperature sensitivity
 *
 * Key AWG design rule: N_max = λ * n_eff / (m * Δλ) must be
 * greater than the number of desired channels.
 *
 * References:
 *   - Smit & van Dam, "PHASAR-based WDM devices", IEEE JSTQE, 1996
 *   - Okamoto, "Fundamentals of Optical Waveguides", 2nd ed. (2006), Ch. 9
 *   - Dragone, "An N×N optical multiplexer", IEEE PTL, 1991
 */

#include <stdio.h>
#include <math.h>
#include "wdm_types.h"
#include "wdm_awg.h"

int main(void)
{
    printf("=== AWG Router Design: 40-Channel DWDM Demultiplexer ===\n\n");

    /* ---- AWG Design ---- */
    awg_params_t params = {0};

    /* Physical parameters for silica-on-silicon PLC AWG */
    params.num_array_waveguides = 120;   /* typical: 40-400 */
    params.waveguide_width_um   = 6.0;   /* μm */
    params.waveguide_height_um  = 6.0;   /* μm */
    params.waveguide_pitch_um   = 15.0;  /* μm — array waveguide pitch */
    params.delta_n              = 0.0075; /* 0.75% index contrast */
    params.n_eff                = 1.450;  /* silica effective index */
    params.n_g                  = 1.475;  /* group index */
    params.dn_dT                = 1.0e-5; /* thermo-optic coefficient */

    double center_wl_nm = 1550.0;
    double channel_spacing_ghz = 100.0;
    int num_channels = 40;

    printf("AWG Design Parameters:\n");
    printf("  Array waveguides:  %d\n", params.num_array_waveguides);
    printf("  Waveguide pitch:   %.1f μm\n", params.waveguide_pitch_um);
    printf("  Effective index:   %.3f\n", params.n_eff);
    printf("  Group index:       %.3f\n", params.n_g);
    printf("  Channel spacing:   %.0f GHz\n", channel_spacing_ghz);
    printf("  Target channels:   %d\n\n", num_channels);

    int ret = awg_design(channel_spacing_ghz, num_channels,
                         center_wl_nm, params.n_eff, params.n_g, &params);

    if (ret != WDM_OK) {
        printf("  ERROR: AWG design failed (code %d)\n", ret);
        return 1;
    }

    printf("Design Results:\n");
    printf("  Grating order:     m = %d\n", params.grating_order);
    printf("  Path increment:    ΔL = %.2f μm\n", params.length_increment_um);
    printf("  Slab radius:       R = %.0f μm\n", params.slab_radius_um);
    printf("  Output ports:      %d\n\n", params.num_output_ports);

    /* ---- AWG Performance Metrics ---- */
    awg_metrics_t metrics;
    ret = awg_compute_metrics(&params, center_wl_nm, &metrics);
    if (ret != WDM_OK) {
        printf("  ERROR: Metrics computation failed\n");
        return 1;
    }

    printf("AWG Performance Metrics:\n");
    printf("  Channel spacing:   %.2f nm / %.1f GHz\n",
           metrics.channel_spacing_nm, metrics.channel_spacing_ghz);
    printf("  Free spectral range: %.1f nm / %.1f GHz\n",
           metrics.fsr_nm, metrics.fsr_ghz);
    printf("  Channels per FSR:  %.1f\n", metrics.num_channels_fsr);
    printf("  Insertion loss:    %.1f dB\n", metrics.insertion_loss_db);
    printf("  Crosstalk:         %.0f dB\n", metrics.crosstalk_db);
    printf("  Non-uniformity:    %.1f dB\n", metrics.nonuniformity_db);
    printf("  3-dB bandwidth:    %.1f GHz (%.0f%% of spacing)\n",
           metrics.passband_3db_ghz,
           100.0 * metrics.passband_3db_ghz / metrics.channel_spacing_ghz);
    printf("  Dispersion:        %.1f ps/nm\n", metrics.dispersion_ps_nm);
    printf("  Temp sensitivity:  %.1f pm/K\n", metrics.temp_sensitivity_pm_K);
    printf("  PDW shift:         %.2f nm\n\n", metrics.pdwavelength_nm);

    /* ---- Spectral Response Simulation ---- */
    printf("Spectral Response Simulation (3 output ports):\n");

    int N_wl = 80;
    double wl_start = 1547.0; /* nm */
    double wl_step  = 0.1;    /* nm */
    double *wls = malloc(N_wl * sizeof(double));
    double *resp = malloc(N_wl * sizeof(double));

    if (!wls || !resp) {
        printf("  Memory allocation failed\n");
        free(wls); free(resp);
        return 1;
    }

    for (int i = 0; i < N_wl; i++) {
        wls[i] = wl_start + i * wl_step;
    }

    /* Simulate ports 18, 19, 20 (center region) */
    int ports[] = {18, 19, 20};
    for (int p = 0; p < 3; p++) {
        ret = awg_spectral_response(&params, ports[p], wls, N_wl, resp);
        if (ret != WDM_OK) continue;

        /* Find peak */
        double peak_wl = wls[0], peak_val = resp[0];
        for (int i = 1; i < N_wl; i++) {
            if (resp[i] > peak_val) { peak_val = resp[i]; peak_wl = wls[i]; }
        }

        /* Find 3-dB bandwidth */
        double bw_3db = 0.0;
        for (int i = 0; i < N_wl; i++) {
            if (resp[i] >= -3.0) {
                if (bw_3db == 0.0) bw_3db = wls[i];
                else bw_3db = wls[i] - bw_3db;
            }
        }

        printf("  Port %2d: peak at %.2f nm, 3-dB BW = %.2f nm",
               ports[p], peak_wl, bw_3db);
        if (p > 0 && peak_wl > 0) {
            /* Check channel spacing */
            static double prev_peak = 0;
            if (prev_peak > 0) {
                printf(" (Δλ = %.2f nm)", peak_wl - prev_peak);
            }
            prev_peak = peak_wl;
        }
        printf("\n");
    }

    /* ---- Phase Error Crosstalk (Monte Carlo) ---- */
    printf("\nPhase Error Crosstalk (Monte Carlo, σ_φ = 0.05 rad):\n");

    double mean_xt, worst_xt;
    ret = awg_phase_error_crosstalk(&params, 0.05, 500, &mean_xt, &worst_xt);
    if (ret == WDM_OK) {
        printf("  Mean crosstalk:      %.1f dB\n", mean_xt);
        printf("  99th percentile XT:  %.1f dB\n", worst_xt);
    }

    free(wls);
    free(resp);

    printf("\nAWG router design complete.\n");
    return 0;
}
