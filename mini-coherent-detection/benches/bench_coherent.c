/**
 * @file bench_coherent.c
 * @brief Performance benchmarks for coherent detection algorithms
 *
 * Benchmarks key DSP operations at realistic data rates:
 *   - Viterbi-Viterbi phase estimation throughput
 *   - CMA equalizer processing speed
 *   - FFT-based frequency estimation
 *   - IQ imbalance correction
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <complex.h>
#include "coherent_detection.h"
#include "phase_estimation.h"
#include "iq_imbalance.h"
#include "polarization_tracking.h"
#include "frequency_recovery.h"
#include "coherent_constellation.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifdef _WIN32
#include <windows.h>
static double get_time_ms(void) {
    LARGE_INTEGER freq, count;
    QueryPerformanceFrequency(&freq);
    QueryPerformanceCounter(&count);
    return (double)count.QuadPart * 1000.0 / (double)freq.QuadPart;
}
#else
static double get_time_ms(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec * 1000.0 + ts.tv_nsec / 1e6;
}
#endif

#define BENCH_ITERATIONS 10000
#define BENCH_WARMUP 500

static unsigned int g_seed = 42;

int main(void)
{
    printf("=== Coherent Detection Performance Benchmarks ===\n");
    printf("Iterations per test: %d (warmup: %d)\n\n", BENCH_ITERATIONS, BENCH_WARMUP);

    double t_start, t_end, total_ms;

    /* =====================================================================
     * Benchmark 1: Viterbi-Viterbi Phase Estimation
     * ===================================================================== */
    {
        vv_estimator_t vv;
        vv_estimator_init(&vv, 4, 64);

        /* Warmup */
        for (int i = 0; i < BENCH_WARMUP; i++) {
            complex_double s = qpsk_constellation_point(i % 4);
            vv_estimator_update(&vv, s);
        }

        t_start = get_time_ms();
        for (int i = 0; i < BENCH_ITERATIONS; i++) {
            complex_double s = qpsk_constellation_point(i % 4);
            vv_estimator_update(&vv, s);
        }
        t_end = get_time_ms();

        total_ms = t_end - t_start;
        double ns_per_op = total_ms * 1e6 / BENCH_ITERATIONS;
        double gops = BENCH_ITERATIONS / (total_ms * 1e-3) / 1e9;

        printf("Viterbi-Viterbi (QPSK, window=64):\n");
        printf("  Total:    %.2f ms\n", total_ms);
        printf("  Per op:   %.1f ns\n", ns_per_op);
        printf("  Throughput: %.2f Gops/s\n", gops);
        printf("\n");

        vv_estimator_free(&vv);
    }

    /* =====================================================================
     * Benchmark 2: IQ Imbalance Correction
     * ===================================================================== */
    {
        iq_imbalance_t imb;
        imb.gain_imbalance = 1.05;
        imb.phase_imbalance_rad = 0.05;
        iq_imbalance_calc_coeffs(&imb);

        complex_double x = 1.0 + 0.0 * I;

        /* Warmup */
        for (int i = 0; i < BENCH_WARMUP; i++) {
            iq_imbalance_apply(&imb, x);
        }

        t_start = get_time_ms();
        for (int i = 0; i < BENCH_ITERATIONS; i++) {
            complex_double y = iq_imbalance_apply(&imb, x);
            (void)y;
        }
        t_end = get_time_ms();

        total_ms = t_end - t_start;
        double ns_per_op = total_ms * 1e6 / BENCH_ITERATIONS;

        printf("IQ Imbalance Apply (2×2 per sample):\n");
        printf("  Total:    %.2f ms\n", total_ms);
        printf("  Per op:   %.1f ns\n", ns_per_op);
        printf("\n");
    }

    /* =====================================================================
     * Benchmark 3: GSO Correction
     * ===================================================================== */
    {
        gso_corrector_t gso;
        gso_corrector_init(&gso, 0.0);

        /* Warmup */
        for (int i = 0; i < BENCH_WARMUP; i++) {
            complex_double s = qpsk_constellation_point(i % 4);
            gso_corrector_accumulate(&gso, s);
        }
        gso_corrector_estimate(&gso);

        complex_double x = 0.5 + 0.5 * I;
        for (int i = 0; i < BENCH_WARMUP; i++) {
            gso_corrector_apply(&gso, x);
        }

        t_start = get_time_ms();
        for (int i = 0; i < BENCH_ITERATIONS; i++) {
            complex_double y = gso_corrector_apply(&gso, x);
            (void)y;
        }
        t_end = get_time_ms();

        total_ms = t_end - t_start;
        double ns_per_op = total_ms * 1e6 / BENCH_ITERATIONS;

        printf("GSO Correction (2×2 matrix apply):\n");
        printf("  Total:    %.2f ms\n", total_ms);
        printf("  Per op:   %.1f ns\n", ns_per_op);
        printf("\n");
    }

    /* =====================================================================
     * Benchmark 4: Constellation Decision
     * ===================================================================== */
    {
        constellation_t con;
        constellation_init(&con, MOD_16QAM);

        /* Warmup */
        complex_double s = con.constellation[0];
        for (int i = 0; i < BENCH_WARMUP; i++) {
            constellation_decide(&con, s);
        }

        t_start = get_time_ms();
        for (int i = 0; i < BENCH_ITERATIONS; i++) {
            int idx = constellation_decide(&con, s);
            (void)idx;
        }
        t_end = get_time_ms();

        total_ms = t_end - t_start;
        double ns_per_op = total_ms * 1e6 / BENCH_ITERATIONS;

        printf("16-QAM Hard Decision (16 distance calcs):\n");
        printf("  Total:    %.2f ms\n", total_ms);
        printf("  Per op:   %.1f ns\n", ns_per_op);
        printf("\n");

        constellation_free(&con);
    }

    /* =====================================================================
     * Benchmark 5: Frequency Compensator
     * ===================================================================== */
    {
        freq_compensator_t comp;
        freq_compensator_init(&comp, 0.05);

        complex_double x = 1.0 + 0.0 * I;

        /* Warmup */
        for (int i = 0; i < BENCH_WARMUP; i++) {
            freq_compensator_apply(&comp, x);
        }

        t_start = get_time_ms();
        for (int i = 0; i < BENCH_ITERATIONS; i++) {
            complex_double y = freq_compensator_apply(&comp, x);
            (void)y;
        }
        t_end = get_time_ms();

        total_ms = t_end - t_start;
        double ns_per_op = total_ms * 1e6 / BENCH_ITERATIONS;

        printf("Frequency Compensator (complex multiply per sample):\n");
        printf("  Total:    %.2f ms\n", total_ms);
        printf("  Per op:   %.1f ns\n", ns_per_op);
        printf("\n");
    }

    printf("=== Benchmarks Complete ===\n");
    printf("Reference: 32 GBaud real-time processing requires\n");
    printf("  < 31.25 ns per sample for single-threaded operation.\n");

    return 0;
}
