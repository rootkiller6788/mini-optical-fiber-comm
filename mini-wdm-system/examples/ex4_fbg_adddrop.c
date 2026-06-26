/**
 * ex4_fbg_adddrop.c — FBG-Based Add-Drop Multiplexer (L6, L7)
 *
 * Demonstrates design and analysis of a Fiber Bragg Grating based
 * optical add-drop multiplexer (OADM) for DWDM systems.
 *
 * An FBG-OADM uses a fiber Bragg grating as a wavelength-selective
 * reflector paired with an optical circulator to drop (extract) one
 * specific wavelength channel from a WDM signal, while letting all
 * other channels pass through.
 *
 * This example:
 *   1. Designs a uniform FBG for dropping Ch. 24 (1550.12 nm)
 *   2. Computes and plots the reflection spectrum
 *   3. Compares apodization profiles for side-lobe suppression
 *   4. Evaluates adjacent channel isolation
 *   5. Analyzes a chirped FBG for dispersion compensation
 *
 * References:
 *   - Erdogan, "Fiber grating spectra", JLT, 1997
 *   - Kashyap, "Fiber Bragg Gratings", 2nd ed. (2010)
 *   - Giles, "Lightwave applications of fiber Bragg gratings",
 *     JLT, 1997
 */

#include <stdio.h>
#include <math.h>
#include <string.h>
#include "wdm_types.h"
#include "wdm_fbg.h"

int main(void)
{
    printf("=== FBG-Based Optical Add-Drop Multiplexer (OADM) ===\n\n");

    /* ---- FBG Design for DWDM Channel Drop ---- */
    double target_wl = 1550.116; /* ITU-T Ch. 34 (193.40 THz) */
    double n_eff = 1.447;        /* SMF-28 effective index */
    double period = fbg_grating_period(target_wl, n_eff);

    printf("FBG Design for DWDM Channel Drop:\n");
    printf("  Target wavelength:  %.3f nm (ITU-T Ch. 34)\n", target_wl);
    printf("  Effective index:    %.3f\n", n_eff);
    printf("  Grating period:     %.2f nm\n", period);
    printf("  Bragg check:        λ_B = 2·%.3f·%.2f = %.3f nm\n\n",
           n_eff, period, fbg_bragg_wavelength(n_eff, period));

    /* ---- Uniform FBG: Reflection Spectrum ---- */
    fbg_params_t fbg = {
        .type              = FBG_TYPE_UNIFORM,
        .apod_type         = FBG_APOD_UNIFORM,
        .bragg_wl_nm       = target_wl,
        .grating_period_nm = period,
        .grating_length_mm = 8.0,    /* 8 mm FBG */
        .n_eff             = n_eff,
        .delta_n_ac        = 2.0e-4, /* moderate index change */
        .num_periods       = (int)(8.0e6 / period) /* ~14,953 periods */
    };

    double kappa = fbg_coupling_coefficient(fbg.delta_n_ac, target_wl, 2.0);
    double kL = kappa * fbg.grating_length_mm * 1e-3;
    double R_max = fbg_peak_reflectivity(kappa, fbg.grating_length_mm * 1e-3);
    double bw_3db = fbg_bandwidth_3db(&fbg, kappa);

    printf("Uniform FBG Parameters:\n");
    printf("  Grating length:     %.1f mm (%d periods)\n",
           fbg.grating_length_mm, fbg.num_periods);
    printf("  Δn_ac (modulation): %.1e\n", fbg.delta_n_ac);
    printf("  Coupling κ:         %.1f m⁻¹\n", kappa);
    printf("  κL product:         %.2f\n", kL);
    printf("  Peak reflectivity:  %.1f%% (%.1f dB)\n",
           R_max * 100.0, 10.0 * log10(R_max > 0 ? R_max : 1e-10));
    printf("  3-dB bandwidth:     %.3f nm (%.1f GHz)\n\n",
           bw_3db, bw_3db * WDM_C0 * 1e-3 / (target_wl * target_wl));

    /* ---- Reflection Spectrum ---- */
    printf("FBG Reflection Spectrum (1549.5–1550.7 nm):\n");
    printf("  %-10s | %12s | %12s\n", "λ (nm)", "Reflectivity", "Transmission (dB)");
    printf("  -----------+--------------+-------------------\n");

    int N = 60;
    double wls[60], refl[60];
    for (int i = 0; i < N; i++) {
        wls[i] = 1549.5 + i * 0.02;
    }

    int ret = fbg_reflection_spectrum_uniform(&fbg, wls, N, refl);
    if (ret != WDM_OK) {
        printf("  ERROR: Spectrum computation failed\n");
        return 1;
    }

    for (int i = 0; i < N; i++) {
        double t_db = 10.0 * log10(1.0 - refl[i] + 1e-10);
        if (i % 5 == 0) {
            printf("  %10.3f | %12.4f | %12.1f\n", wls[i], refl[i], t_db);
        }
    }

    /* ---- Adjacent Channel Isolation ---- */
    printf("\nAdjacent Channel Isolation (100 GHz spacing):\n");

    double adj_refl_db;
    ret = fbg_adjacent_channel_isolation(&fbg, 100.0, &adj_refl_db);
    if (ret == WDM_OK) {
        printf("  FBG reflectivity at adjacent ch: %.1f dB\n", adj_refl_db);
        printf("  Channel isolation:                %.1f dB\n",
               -adj_refl_db);
    }

    /* ---- Apodization Comparison ---- */
    printf("\nApodization Profile Comparison (side-lobe suppression):\n");
    printf("  %-14s | %14s | %14s\n",
           "Profile", "Center", "Edge (z=0)");
    printf("  ----------------+----------------+----------------\n");

    fbg_apod_type_t apod_types[] = {
        FBG_APOD_UNIFORM, FBG_APOD_GAUSSIAN, FBG_APOD_RAISED_COS,
        FBG_APOD_TANH, FBG_APOD_HAMMING, FBG_APOD_BLACKMAN
    };
    const char *apod_names[] = {
        "Uniform", "Gaussian", "Raised-cos", "Tanh", "Hamming", "Blackman"
    };

    for (int a = 0; a < 6; a++) {
        double center_val = fbg_apodization(apod_types[a], 0.5);
        double edge_val   = fbg_apodization(apod_types[a], 0.0);
        printf("  %-14s | %14.4f | %14.4f\n",
               apod_names[a], center_val, edge_val);
    }

    printf("\n  → Blackman & Tanh provide best side-lobe suppression.\n");
    printf("  → Uniform has strong side-lobes (undesirable for OADM).\n");

    /* ---- Chirped FBG for Dispersion Compensation ---- */
    printf("\n--- Chirped FBG: Dispersion Compensation ---\n");

    fbg_params_t chirped_fbg = {
        .type              = FBG_TYPE_CHIRPED,
        .apod_type         = FBG_APOD_GAUSSIAN,
        .bragg_wl_nm       = 1550.0,
        .grating_period_nm = period,
        .grating_length_mm = 100.0,   /* 10 cm for dispersion comp */
        .n_eff             = n_eff,
        .delta_n_ac        = 1.0e-4,
        .chirp_nm_per_cm   = 0.5       /* 0.5 nm/cm chirp */
    };

    double chirp_bw = fbg_chirped_bandwidth(&chirped_fbg);
    double chirp_kappa = fbg_coupling_coefficient(
        chirped_fbg.delta_n_ac, 1550.0, 2.0);
    double chirp_disp = fbg_dispersion_at_bragg(&chirped_fbg, chirp_kappa);

    printf("  Grating length:     %.0f mm\n", chirped_fbg.grating_length_mm);
    printf("  Chirp rate:         %.1f nm/cm\n", chirped_fbg.chirp_nm_per_cm);
    printf("  Chirped bandwidth:  %.1f nm\n", chirp_bw);
    printf("  Dispersion @ Bragg: %.0f ps/nm\n", chirp_disp);
    printf("\n  A chirped FBG can compensate hundreds of km of\n");
    printf("  fiber dispersion (~17 ps/nm·km × 100 km = 1700 ps/nm)\n");
    printf("  in a compact 10 cm device.\n");

    printf("\nFBG add-drop multiplexer design complete.\n");
    return 0;
}
