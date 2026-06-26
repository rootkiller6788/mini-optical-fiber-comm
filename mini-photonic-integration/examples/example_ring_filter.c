/**
 * @file example_ring_filter.c
 * @brief End-to-end: Ring resonator filter design and spectral analysis (L6)
 *
 * Demonstrates: ring resonator design for target FSR/Q/extinction,
 * through-port and drop-port spectral response, and WDM channel demux.
 */

#include <math.h>
#include <stdio.h>
#include "photonic_defs.h"
#include "photonic_design.h"
#include "photonic_coupled_mode.h"

int main(void) {
    printf("=== Ring Resonator Filter Design ===\n\n");
    double lambda = 1550e-9;
    photonic_waveguide_t wg = photonic_design_strip_waveguide(
        lambda, 1, PHOTONIC_SI_N_1550NM, PHOTONIC_SIO2_N_1550NM, 220e-9);
    wg.te_mode.n_g = 4.2;
    double fsr_target = 100e9;
    double q_target = 10000.0;
    double er_target = 20.0;
    photonic_ring_resonator_t ring = photonic_design_ring_filter(
        fsr_target, q_target, er_target, lambda, &wg);
    printf("Ring Design:\n");
    printf("  Radius = %.2f um\n", ring.radius * 1e6);
    printf("  FSR = %.1f GHz (%.2f nm)\n", ring.fsr_hz*1e-9, ring.fsr_nm);
    printf("  Q-factor = %.0f\n", ring.q_factor);
    printf("  Finesse = %.1f\n", ring.finesse);
    printf("  FWHM = %.4f nm\n", ring.fwhm_nm);
    printf("  Extinction = %.1f dB\n", ring.extinction_db);
    printf("  Self-coupling t = %.4f\n", ring.self_coupling);
    printf("  Azimuthal order m = %u\n", ring.azimuthal_order);
    double L_rt = 2.0 * PHOTONIC_PI * ring.radius;
    printf("  Round-trip length = %.2f um\n", L_rt * 1e6);

    printf("\nSpectral Scan (through-port):\n");
    int n_points = 21;
    double lambda_center = ring.resonance_wl;
    double span = ring.fsr_nm * 1e-9 * 3;
    for (int i = 0; i < n_points; i++) {
        double wl = lambda_center + (i - n_points/2) * span / n_points;
        double phi = 2.0 * PHOTONIC_PI * ring.group_index * L_rt / wl;
        double t = ring.self_coupling;
        double a = pow(10.0, -ring.roundtrip_loss_db/20.0);
        double num = t*t + a*a - 2*t*a*cos(phi);
        double den = 1.0 + t*t*a*a - 2*t*a*cos(phi);
        double T = num / den;
        printf("  WL=%.4f nm  T=%.4f  (%.1f dB)\n",
               wl*1e9, T, 10.0*log10(T));
    }
    printf("\n=== Complete ===\n");
    return 0;
}
