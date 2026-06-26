/**
 * @file test_design.c
 * @brief Tests for PIC design algorithms (L5, L6)
 */

#include <math.h>
#include <assert.h>
#include <stdio.h>
#include "photonic_defs.h"
#include "photonic_design.h"

static void test_waveguide_design(void) {
    photonic_waveguide_t wg = photonic_design_strip_waveguide(
        1550e-9, 1, 3.477, 1.444, 220e-9);
    assert(wg.width > 200e-9 && wg.width < 600e-9);
    assert(wg.n_modes == 1);
    assert(wg.te_mode.n_eff > 2.0);
    printf("PASS: single-mode WG design\n");
}

static void test_3db_coupler(void) {
    photonic_waveguide_t wg = photonic_design_strip_waveguide(
        1550e-9, 1, 3.477, 1.444, 220e-9);
    photonic_directional_coupler_t dc = photonic_design_3db_coupler(
        &wg, 200e-9, 1550e-9);
    assert(dc.coupling_length > 0.0);
    assert(dc.kappa > 0.0);
    printf("PASS: 3dB coupler design\n");
}

static void test_ring_filter(void) {
    photonic_waveguide_t wg = photonic_design_strip_waveguide(
        1550e-9, 1, 3.477, 1.444, 220e-9);
    wg.te_mode.n_g = 4.2;
    photonic_ring_resonator_t ring = photonic_design_ring_filter(
        100e9, 10000.0, 20.0, 1550e-9, &wg);
    assert(ring.radius > 1e-6 && ring.radius < 500e-6);
    assert(ring.q_factor > 0.0);
    printf("PASS: ring filter design\n");
}

static void test_awg(void) {
    photonic_awg_t awg = photonic_design_awg(8, 1.6, 1550.0, 2.8, 2.8, 4.2);
    assert(awg.n_channels == 8);
    assert(awg.n_array_wgs >= 20);
    assert(awg.delta_L_um > 0.0);
    printf("PASS: AWG design\n");
}

static void test_link_budget(void) {
    double losses[] = {3.0, 4.0, 2.0, 1.5, 0.5};
    double margin;
    photonic_design_link_budget(0.0, losses, 5, 20.0, -25.0, -15.0, &margin);
    printf("PASS: link budget (margin=%.2f dB)\n", margin);
}

int main(void) {
    printf("=== test_design ===\n");
    test_waveguide_design();
    test_3db_coupler();
    test_ring_filter();
    test_awg();
    test_link_budget();
    printf("All tests passed.\n");
    return 0;
}
