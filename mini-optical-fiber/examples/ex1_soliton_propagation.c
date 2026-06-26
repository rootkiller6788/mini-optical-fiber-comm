/**
 * ex1_soliton_propagation.c — Fundamental Soliton Propagation Demo
 *
 * Demonstrates the defining property of optical solitons:
 * a fundamental soliton (N=1) maintains its temporal shape
 * during propagation in lossless, anomalous-dispersion fiber.
 *
 * This example solves the NLSE via SSFM and verifies that:
 *   1. N=1 soliton retains its sech profile over multiple dispersion lengths
 *   2. N=3 higher-order soliton undergoes periodic compression and splitting
 *   3. Non-soliton Gaussian pulse broadens significantly
 *
 * Reference: Agrawal, "Nonlinear Fiber Optics" (6th Ed), Ch. 5
 *            Hasegawa & Tappert, APL (1973) — first soliton prediction
 *
 * L6 (Canonical Problem): Soliton propagation in optical fiber
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
#include <assert.h>

#include "../include/fiber_types.h"
#include "../include/fiber_propagation.h"
#include "../include/fiber_nonlinear.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Forward declaration from fiber_modes.c */
extern double material_dispersion_silica(double wavelength_nm);

static void print_pulse_info(const char *label, const OpticalSignal *sig)
{
    double fwhm = pulse_fwhm(sig);
    double rms  = pulse_rms_width(sig);
    double peak = sig->peak_power;
    double E    = pulse_energy(sig);

    printf("  %s:\n", label);
    printf("    FWHM     = %.2f ps\n", fwhm);
    printf("    RMS width = %.2f ps\n", rms);
    printf("    Peak P    = %.3f mW\n", peak);
    printf("    Energy    = %.3f pJ\n", E);
}

int main(void)
{
    printf("\n============================================\n");
    printf("  Example 1: Optical Soliton Propagation\n");
    printf("============================================\n\n");

    /* ---- Fiber Parameters (SMF-28 at 1550 nm) ---- */
    double alpha_dB_km  = 0.2;       /* Attenuation */
    double D_ps_nm_km   = 17.0;      /* Dispersion */
    double S_slope      = 0.06;      /* Dispersion slope */
    double gamma_W_km   = 1.3;       /* Nonlinear coefficient */
    double length_km     = 50.0;      /* Total length */

    double T0_ps  = 5.0;              /* Soliton pulse width */
    double beta2  = -D_ps_nm_km * 1550.0 * 1550.0
                    / (2.0 * M_PI * 299792.458);  /* ≈ -21.6 ps^2/km */

    /* ---- Fundamental Soliton (N=1) ---- */
    double P0_N1 = soliton_peak_power(1, gamma_W_km, T0_ps, beta2);
    double z0    = soliton_period(T0_ps, beta2);

    printf("Soliton period z0 = %.2f km\n", z0);
    printf("N=1 peak power   = %.3f mW\n\n", P0_N1*1000.0);

    /* Propagate over 5 soliton periods */
    OpticalSignal *sig_N1 = optical_signal_alloc(2048, 400.0);
    optical_signal_set_sech(sig_N1, P0_N1 * 1000.0, T0_ps, 1550.0);

    NLSEContext *ctx = nlse_context_alloc(0.0, D_ps_nm_km, S_slope,
                                           gamma_W_km, 5.0 * z0, z0 / 20.0);
    FFTWorkspace *ws = fft_workspace_alloc(2048, sig_N1->dt);

    print_pulse_info("Initial (N=1 soliton)", sig_N1);

    ctx->use_raman = 1;  /* Include Raman for realism */
    nlse_propagate(ctx, sig_N1, ws);

    print_pulse_info("After 5·z0 (N=1 soliton)", sig_N1);

    /* ---- Higher-order Soliton (N=3) ---- */
    double P0_N3 = soliton_peak_power(3, gamma_W_km, T0_ps, beta2);

    OpticalSignal *sig_N3 = optical_signal_alloc(2048, 400.0);
    optical_signal_set_sech(sig_N3, P0_N3 * 1000.0, T0_ps, 1550.0);

    NLSEContext *ctx_N3 = nlse_context_alloc(0.0, D_ps_nm_km, S_slope,
                                              gamma_W_km, z0, z0 / 50.0);
    FFTWorkspace *ws_N3 = fft_workspace_alloc(2048, sig_N3->dt);

    print_pulse_info("\nInitial (N=3 soliton)", sig_N3);

    nlse_propagate(ctx_N3, sig_N3, ws_N3);

    print_pulse_info("After 1·z0 (N=3 soliton)", sig_N3);

    /* ---- Gaussian Pulse (linear regime) ---- */
    OpticalSignal *sig_gauss = optical_signal_alloc(2048, 400.0);
    optical_signal_set_gaussian(sig_gauss, P0_N1 * 1000.0,
                                 2.0 * T0_ps * 1.665, 0.0, 1550.0);

    NLSEContext *ctx_lin = nlse_context_alloc(0.0, D_ps_nm_km, S_slope,
                                               0.0, 5.0 * z0, z0 / 20.0);
    FFTWorkspace *ws_lin = fft_workspace_alloc(2048, sig_gauss->dt);

    print_pulse_info("\nInitial (Gaussian, linear)", sig_gauss);

    nlse_propagate(ctx_lin, sig_gauss, ws_lin);

    print_pulse_info("After 5·z0 (broadened)", sig_gauss);

    /* ---- Cleanup ---- */
    optical_signal_free(sig_N1);
    optical_signal_free(sig_N3);
    optical_signal_free(sig_gauss);
    nlse_context_free(ctx);
    nlse_context_free(ctx_N3);
    nlse_context_free(ctx_lin);
    fft_workspace_free(ws);
    fft_workspace_free(ws_N3);
    fft_workspace_free(ws_lin);

    printf("\n============================================\n");
    printf("  Soliton propagation complete.\n");
    printf("============================================\n\n");

    return 0;
}
