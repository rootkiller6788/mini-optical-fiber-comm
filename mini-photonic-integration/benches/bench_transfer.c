/**
 * @file bench_transfer.c
 * @brief Performance benchmark: S-matrix cascade and Bragg grating TMM
 */

#include <math.h>
#include <stdio.h>
#include <time.h>
#include <complex.h>
#include "photonic_defs.h"
#include "photonic_transfer.h"

static double bench_smatrix_cascade(int n_iter) {
    photonic_smatrix_2x2_t S = photonic_smatrix_identity();
    clock_t start = clock();
    for (int i = 0; i < n_iter; i++) {
        photonic_smatrix_2x2_t S2 = photonic_smatrix_waveguide(2.5, 1e-6, 1550e-9);
        double complex r = 0.1 * i / n_iter;
        double complex t = csqrt(1.0 - r*conj(r));
        photonic_smatrix_2x2_t S3 = photonic_smatrix_partial_reflector(r, t, 0.0);
        S = photonic_smatrix_cascade(S, S2);
        S = photonic_smatrix_cascade(S, S3);
    }
    clock_t end = clock();
    return (double)(end - start) / CLOCKS_PER_SEC;
}

static double bench_bragg_grating(int n_iter) {
    photonic_bragg_grating_t grating = photonic_bragg_grating_design(
        1550e-9, 2.5, 500e-6, 0.01);
    clock_t start = clock();
    double R, T, phi_r, gd;
    for (int i = 0; i < n_iter; i++) {
        double lambda = 1549e-9 + (i % 100) * 0.02e-9;
        photonic_bragg_grating_response(&grating, lambda, &R, &T, &phi_r, &gd);
    }
    clock_t end = clock();
    return (double)(end - start) / CLOCKS_PER_SEC;
}

int main(void) {
    printf("=== Benchmark: Transfer Matrix Operations ===\n");
    int n_iter = 100000;
    double t_smatrix = bench_smatrix_cascade(n_iter);
    printf("S-matrix cascade (2 cascades x %d iter): %.4f s (%.1f ns/op)\n",
           n_iter, t_smatrix, t_smatrix / n_iter * 1e9 / 2);
    int n_bragg = 10000;
    double t_bragg = bench_bragg_grating(n_bragg);
    printf("Bragg grating response (%d iter): %.4f s (%.1f us/op)\n",
           n_bragg, t_bragg, t_bragg / n_bragg * 1e6);
    printf("=== Benchmark Complete ===\n");
    return 0;
}
