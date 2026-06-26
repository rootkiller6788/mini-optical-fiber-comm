/**
 * @file example_pic_transceiver.c
 * @brief End-to-end: 100G CWDM4 PIC transceiver design and link analysis (L7)
 *
 * Demonstrates a complete PIC-based optical transceiver:
 * DFB laser array, MZI modulators, MUX/DEMUX, photodetectors,
 * and full link budget analysis for datacom applications.
 *
 * Reference: IEEE 802.3bs 400GBASE-FR8 / 100GBASE-CWDM4
 *            "Silicon Photonics for Data Centers" - Absil et al. (2015)
 */

#include <math.h>
#include <stdio.h>
#include "photonic_defs.h"
#include "photonic_design.h"
/* Application functions declared in photonic_defs.h */

int main(void) {
    printf("=== 100G CWDM4 PIC Transceiver Design ===\n\n");
    photonic_cwdm4_spec_t spec;
    photonic_cwdm4_spec_init(&spec);
    printf("CWDM4 Wavelength Grid:\n");
    for (int i = 0; i < 4; i++) {
        double freq_thz = PHOTONIC_C0 / (spec.wavelengths_nm[i] * 1e-9) * 1e-12;
        printf("  Lane %d: %.1f nm (%.2f THz)\n", i, spec.wavelengths_nm[i], freq_thz);
    }
    printf("Tx power: %.1f dBm, Rx sens: %.1f dBm OMA\n",
           spec.tx_power_dbm, spec.rx_sensitivity_dbm_OMA);

    printf("\n--- Optical Link Budget ---\n");
    double p_tx = spec.tx_power_dbm;
    double losses[] = {3.0, 1.5, 0.86, 4.0, 2.0, 2.0, 1.0};
    int n_loss = 7;
    double total_loss = 0.0;
    const char *comp_names[] = {
        "MZI modulator", "MUX (cascaded MZI)", "2km SMF @ 0.43dB/km",
        "DEMUX (AWG)", "Edge coupler (fiber-chip)", "Waveguide routing", "Connector/splice"
    };
    for (int i = 0; i < n_loss; i++) {
        printf("  %-30s: %.2f dB\n", comp_names[i], losses[i]);
        total_loss += losses[i];
    }
    double ext_penalty = -10.0*log10(1.0-pow(10.0,-20.0/10.0));
    double xtalk_penalty = -10.0*log10(1.0-pow(10.0,-25.0/10.0));
    double disp_penalty = 1.0;
    double p_rx = p_tx - total_loss - ext_penalty - xtalk_penalty - disp_penalty;
    double margin = p_rx - spec.rx_sensitivity_dbm_OMA;
    printf("  %-30s: %.2f dB\n", "Total insertion loss", total_loss);
    printf("  %-30s: %.2f dB\n", "Extinction ratio penalty", ext_penalty);
    printf("  %-30s: %.2f dB\n", "Crosstalk penalty", xtalk_penalty);
    printf("  %-30s: %.2f dB\n", "Dispersion penalty", disp_penalty);
    printf("  %-30s: %.2f dBm\n", "Received power (OMA)", p_rx);
    printf("  %-30s: %.2f dB\n", "Link margin", margin);
    printf("  %-30s: %s\n", "Feasibility", margin >= 3.0 ? "PASS" : "FAIL");

    printf("\n--- Laser Specifications ---\n");
    photonic_laser_t laser;
    photonic_laser_init_dfb_1550(&laser);
    printf("  DFB laser @ 1550nm: Ith=%.1fmA, SE=%.2fW/A\n",
           laser.threshold_current_ma, laser.slope_efficiency_w_a);
    printf("  SMSR=%.0fdB, Linewidth=%.0fkHz, RIN=%.0fdB/Hz\n",
           laser.smsr_db, laser.linewidth_khz, laser.rin_db_hz);

    printf("\n--- MZI Modulator Design per Lane ---\n");
    photonic_waveguide_t wg = photonic_design_strip_waveguide(
        1550e-9, 1, PHOTONIC_SI_N_1550NM, PHOTONIC_SIO2_N_1550NM, 220e-9);
    photonic_mzi_t mzi = photonic_design_mzi_modulator(1.5, 35.0, 1550e-9, &wg);
    printf("  Vpi*L=%.1f V*cm, BW=%.1f GHz, IL=%.1f dB\n",
           mzi.vpi_L, mzi.bandwidth_ghz, mzi.insertion_loss_db);

    printf("\n--- Photodetector (per lane) ---\n");
    photonic_pd_t pd;
    photonic_pd_init_wg_ge(&pd);
    double p_rx_w = photonic_dbm_to_watts(p_rx);
    double snr = photonic_pd_snr(&pd, p_rx_w, 25e9, 300.0, 50.0, -145.0);
    printf("  Ge WG-PD: R=%.1f A/W, Idark=%.0f nA, BW=%.0f GHz\n",
           pd.responsivity_a_w, pd.dark_current_na, pd.bandwidth_ghz);
    printf("  SNR at Rx: %.1f dB\n", 10.0*log10(snr));

    printf("\n=== 100G CWDM4 PIC Transceiver Design Complete ===\n");
    return 0;
}
