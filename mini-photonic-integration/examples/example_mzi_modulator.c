/**
 * @file example_mzi_modulator.c
 * @brief End-to-end: MZI modulator design and OOK transfer function (L6)
 *
 * Demonstrates: waveguide design, modulator sizing for Vpi/BW,
 * electro-optic transfer function, and link budget analysis.
 */

#include <math.h>
#include <stdio.h>
#include "photonic_defs.h"
#include "photonic_design.h"

int main(void) {
    printf("=== MZI Modulator Design for 50G OOK ===\n\n");
    double lambda = 1550e-9;
    photonic_waveguide_t wg = photonic_design_strip_waveguide(
        lambda, 1, PHOTONIC_SI_N_1550NM, PHOTONIC_SIO2_N_1550NM, 220e-9);
    printf("Step 1: Single-mode WG: w=%.0fnm, neff=%.4f\n",
           wg.width * 1e9, wg.te_mode.n_eff);
    photonic_mzi_t mzi = photonic_design_mzi_modulator(2.0, 50.0, lambda, &wg);
    printf("Step 2: MZI: L_arm=%.0fum, Vpi*L=%.1f V*cm, BW=%.1f GHz\n",
           mzi.arm_length * 1e6, mzi.vpi_L, mzi.bandwidth_ghz);
    printf("\nStep 3: Transfer function P_out/P_in = cos^2(pi*V/2/Vpi):\n");
    double v_swing = 2.0;
    for (int i = 0; i <= 10; i++) {
        double v = i * v_swing / 10.0;
        double phi = PHOTONIC_PI * v / v_swing;
        double T = cos(phi/2.0) * cos(phi/2.0);
        printf("  V=%.2f  T=%.4f  (%s)\n", v, T, T > 0.5 ? "ON" : "OFF");
    }
    double losses[] = {mzi.insertion_loss_db, 0.4, 3.0};
    double margin;
    photonic_design_link_budget(0.0, losses, 3, 20.0, -25.0, -15.0, &margin);
    printf("\nStep 4: Link margin for 2km SMF: %.1f dB\n", margin);
    printf("=== Complete ===\n");
    return 0;
}
