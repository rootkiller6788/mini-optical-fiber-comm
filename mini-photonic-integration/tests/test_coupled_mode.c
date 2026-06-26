/**
 * @file test_coupled_mode.c
 * @brief Tests for coupled mode theory (L3, L4, L5)
 */

#include <math.h>
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <complex.h>
#include "photonic_defs.h"
#include "photonic_coupled_mode.h"

#define TOL 1e-8

static void test_cmt_power_transfer(void) {
    double kappa = 1000.0;
    double Lc = PHOTONIC_PI / (2.0 * kappa);
    photonic_cmt_state_t state = photonic_cmt_propagate_total(
        1.0, 0.0, kappa, 0.0, Lc);
    double P2 = creal(state.A2 * conj(state.A2));
    assert(fabs(P2 - 1.0) < TOL);
    printf("PASS: CMT complete transfer\n");
}

static void test_supermode_kappa(void) {
    double kappa = photonic_cmt_kappa_from_supermodes(2.451, 2.449, 1550e-9);
    assert(kappa > 1000.0);
    printf("PASS: kappa from supermodes\n");
}

static void test_array_diffraction(void) {
    photonic_cmt_array_t *arr = photonic_cmt_array_alloc(5, 0.0, 500.0);
    assert(arr != NULL);
    double *power = malloc(5 * sizeof(double));
    assert(power != NULL);
    photonic_cmt_array_diffraction(arr, 100e-6, power);
    double total = 0.0;
    for (int i = 0; i < 5; i++) total += power[i];
    assert(fabs(total - 1.0) < TOL);
    free(power);
    photonic_cmt_array_free(arr);
    printf("PASS: array diffraction\n");
}

static void test_contra_directional(void) {
    double complex A_p_out, A_m_out;
    photonic_cmt_contra_directional(1.0, 50000.0, 0.0, 500e-6,
                                     &A_p_out, &A_m_out);
    double R = creal(A_m_out * conj(A_m_out));
    double T = creal(A_p_out * conj(A_p_out));
    assert(R > 0.0 && R <= 1.001);
    assert(fabs(R + T - 1.0) < TOL);
    printf("PASS: contra-directional\n");
}

int main(void) {
    printf("=== test_coupled_mode ===\n");
    test_cmt_power_transfer();
    test_supermode_kappa();
    test_array_diffraction();
    test_contra_directional();
    printf("All tests passed.\n");
    return 0;
}
