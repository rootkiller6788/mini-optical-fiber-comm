/**
 * @file test_transfer.c
 * @brief Tests for transfer matrix and S-parameter methods (L3, L4)
 */

#include <math.h>
#include <assert.h>
#include <stdio.h>
#include <complex.h>
#include "photonic_defs.h"
#include "photonic_transfer.h"

#define TOL 1e-8

static void test_smatrix_identity(void) {
    photonic_smatrix_2x2_t S = photonic_smatrix_identity();
    double T, R;
    photonic_smatrix_power_coefficients(S, &T, &R);
    assert(fabs(T - 1.0) < TOL);
    assert(fabs(R) < TOL);
    printf("PASS: S-matrix identity\n");
}

static void test_fresnel_TE(void) {
    double complex r, t;
    photonic_fresnel_coefficients(1.0, 1.5, 0.0, PHOTONIC_POL_TE, &r, &t);
    assert(fabs(creal(r) + 0.2) < 0.01);
    assert(fabs(creal(t) - 0.8) < 0.01);
    printf("PASS: Fresnel TE normal\n");
}

static void test_brewster_angle(void) {
    double theta_B = photonic_brewster_angle(1.0, 1.5);
    assert(theta_B > 0.0 && theta_B < PHOTONIC_PI / 2.0);
    double complex r_tm, t_tm;
    photonic_fresnel_coefficients(1.0, 1.5, theta_B, PHOTONIC_POL_TM, &r_tm, &t_tm);
    assert(cabs(r_tm) < 0.01);
    printf("PASS: Brewster angle\n");
}

static void test_bragg_grating(void) {
    photonic_bragg_grating_t grating = photonic_bragg_grating_design(
        1550e-9, 2.5, 500e-6, 0.01);
    double R, T, phi_r, gd;
    photonic_bragg_grating_response(&grating, 1550e-9, &R, &T, &phi_r, &gd);
    assert(R > 0.0 && R < 1.0);
    assert(fabs(R + T - 1.0) < 0.01);
    printf("PASS: Bragg grating\n");
}

static void test_nport_smatrix(void) {
    photonic_smatrix_n_t *S = photonic_smatrix_n_alloc(4);
    assert(S != NULL);
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            photonic_smatrix_n_set(S, i, j, (i == j) ? 1.0 : 0.0);
    assert(photonic_smatrix_n_unitarity_check(S) < 1e-8);
    assert(photonic_smatrix_n_is_reciprocal(S) == 1);
    photonic_smatrix_n_free(S);
    printf("PASS: N-port S-matrix\n");
}

int main(void) {
    printf("=== test_transfer ===\n");
    test_smatrix_identity();
    test_fresnel_TE();
    test_brewster_angle();
    test_bragg_grating();
    test_nport_smatrix();
    printf("All tests passed.\n");
    return 0;
}
