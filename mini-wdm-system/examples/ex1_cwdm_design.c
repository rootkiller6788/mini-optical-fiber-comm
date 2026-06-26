/**
 * ex1_cwdm_design.c — 18-Channel CWDM System Design (L6, L7)
 *
 * Demonstrates the design of a Coarse WDM (CWDM) system per ITU-T G.694.2.
 * CWDM uses 18 channels from 1271 nm to 1611 nm with 20 nm spacing,
 * enabling low-cost WDM for metro/access networks (up to ~80 km).
 *
 * This example:
 *   1. Lists all 18 CWDM channel wavelengths
 *   2. Computes the CWDM link power budget
 *   3. Estimates OSNR for each channel
 *   4. Identifies channels at the O-band water peak (1383 nm)
 *
 * CWDM is the cost-effective WDM solution for:
 *   - Metropolitan area networks (MAN)
 *   - Enterprise campus interconnects
 *   - Mobile backhaul (4G/5G)
 *   - Cable TV distribution
 *
 * References:
 *   - ITU-T G.694.2
 *   - ITU-T G.695 (CWDM optical interfaces)
 *   - Keiser, "Optical Fiber Communications", 5th ed. (2021), Ch. 11.4
 */

#include <stdio.h>
#include <math.h>
#include "wdm_types.h"
#include "wdm_link_budget.h"
#include "wdm_mux_demux.h"

int main(void)
{
    printf("=== CWDM 18-Channel System Design (ITU-T G.694.2) ===\n\n");

    /* ---- CWDM Channel List ---- */
    printf("CWDM Nominal Wavelength Channels:\n");
    printf("  Channel | Wavelength (nm) | Band\n");
    printf("  --------+------------------+------\n");

    const char *bands[] = {
        "O-band ", "O-band ", "O-band (zero disp.)", "O-band ",
        "E-band (water peak)", "E-band ", "E-band ", "E-band ",
        "S-band ", "S-band ", "S-band ", "S-band ",
        "C-band (lowest loss)", "C-band ", "C-band ", "L-band ",
        "L-band ", "L-band "
    };

    for (int i = 0; i < CWDM_NUM_CHANNELS; i++) {
        double wl = wdm_cwdm_wavelength(i);
        double freq = wdm_wavelength_to_freq(wl);
        printf("  %7d | %10.1f nm | %s\n", i, wl, bands[i]);
    }

    /* ---- CWDM Link Budget ---- */
    printf("\n--- CWDM Link Power Budget ---\n");

    /* CWDM typically uses no amplifiers (unamplified links).
     * Maximum reach is limited by fiber loss and receiver sensitivity. */
    double fiber_length = 50.0; /* km — typical CWDM reach */
    double attenuation = 0.35;  /* dB/km at O-band (~1310 nm) */
    double splice_loss = 0.1;
    double connector_loss = 0.3;
    int num_splices = 2;
    int num_connectors = 2;
    double mux_loss = 3.5;   /* CWDM mux typically 2-5 dB */
    double demux_loss = 3.5;

    double total_loss = wdm_total_passive_loss(
        fiber_length, attenuation, num_splices, splice_loss,
        num_connectors, connector_loss, mux_loss, demux_loss);

    double tx_power = 0.0;   /* dBm — CWDM typically uses DFB lasers */
    double rx_power = tx_power - total_loss;
    double sensitivity = -24.0; /* dBm — typical 2.5 Gbps APD receiver */
    double margin = rx_power - sensitivity;

    printf("  Fiber length:        %.0f km\n", fiber_length);
    printf("  Attenuation:         %.2f dB/km\n", attenuation);
    printf("  Total passive loss:  %.2f dB\n", total_loss);
    printf("  Tx power per ch:     %.1f dBm\n", tx_power);
    printf("  Rx power per ch:     %.1f dBm\n", rx_power);
    printf("  Receiver sensitivity: %.1f dBm\n", sensitivity);
    printf("  Power margin:        %.1f dB\n", margin);
    printf("  Link status:         %s\n", margin > 0 ? "FEASIBLE ✓" : "FAILED");

    /* ---- CWDM OSNR Estimate ---- */
    printf("\n--- CWDM OSNR (Unamplified) ---\n");

    /* Without amplifiers, OSNR is limited by receiver thermal noise
     * and transmitter relative intensity noise (RIN), not ASE.
     * For a PIN photodiode receiver at 2.5 Gbps:
     *   Thermal noise limited sensitivity ≈ -24 dBm
     *   Equivalent OSNR ≈ 20-25 dB
     */
    double wavelength_nm = 1551.0;
    double freq_hz = WDM_C0 / (wavelength_nm * 1e-9);
    double h_nu_b_ref_mw = WDM_H_PLANCK * freq_hz * 12.5e9 * 1e3;
    double noise_floor_dbm = 10.0 * log10(h_nu_b_ref_mw);

    printf("  Center wavelength:   %.1f nm\n", wavelength_nm);
    printf("  Photon energy:       %.2e J\n", WDM_H_PLANCK * freq_hz);
    printf("  Noise floor (0.1nm): %.1f dBm\n", noise_floor_dbm);
    printf("  Signal power:        %.1f dBm\n", rx_power);
    printf("  Approx OSNR:         %.1f dB\n", rx_power - noise_floor_dbm);

    /* ---- Water Peak Warning ---- */
    printf("\n--- E-Band Water Peak Note ---\n");
    printf("  CWDM channels 5-8 (1371-1431 nm) operate near the\n");
    printf("  fiber water peak (OH- absorption at 1383 nm).\n");
    printf("  Use low-water-peak fiber (ITU-T G.652.C/D) or avoid\n");
    printf("  these channels for longest reach (>40 km).\n");

    printf("\nCWDM design complete.\n");
    return 0;
}
