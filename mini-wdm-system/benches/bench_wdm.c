/**
 * bench_wdm.c — Performance Benchmarks for mini-wdm-system
 *
 * Measures throughput for key WDM computations:
 *   - 100k OSNR calculations
 *   - 10k FBG spectral simulations
 *   - 1000 AWG spectral response evaluations
 *   - RWA solver on 50-node mesh network
 */
#include <stdio.h>
#include <time.h>
#include <math.h>
#include <string.h>
#include "wdm_types.h"
#include "wdm_link_budget.h"
#include "wdm_fbg.h"
#include "wdm_awg.h"
#include "wdm_rwa.h"

static double time_diff_sec(clock_t start, clock_t end)
{
    return (double)(end - start) / CLOCKS_PER_SEC;
}

int main(void)
{
    printf("=== mini-wdm-system Benchmarks ===\n\n");

    /* ---- OSNR Calculation Throughput ---- */
    printf("OSNR multi-span (100k iterations):\n");
    clock_t t0 = clock();
    for (int i = 0; i < 100000; i++) {
        wdm_osnr_multi_span(0.0, 10, 17.6 + i * 0.001, 5.0, 1550.0, 12.5);
    }
    clock_t t1 = clock();
    printf("  Time: %.2f ms (%.0f ops/sec)\n",
           time_diff_sec(t0, t1) * 1000.0,
           100000.0 / time_diff_sec(t0, t1));

    /* ---- FBG Spectral Simulation ---- */
    printf("FBG reflection spectrum (10k × 100 points):\n");
    fbg_params_t fbg = {
        .type = FBG_TYPE_UNIFORM,
        .apod_type = FBG_APOD_GAUSSIAN,
        .bragg_wl_nm = 1550.0,
        .grating_period_nm = 535.6,
        .grating_length_mm = 10.0,
        .n_eff = 1.447,
        .delta_n_ac = 2.0e-4
    };
    double wls[100], refl[100];
    for (int i = 0; i < 100; i++) wls[i] = 1549.5 + i * 0.01;

    t0 = clock();
    for (int k = 0; k < 10000; k++) {
        fbg_reflection_spectrum_uniform(&fbg, wls, 100, refl);
    }
    t1 = clock();
    printf("  Time: %.2f ms (%.0f spectra/sec)\n",
           time_diff_sec(t0, t1) * 1000.0,
           10000.0 / time_diff_sec(t0, t1));

    /* ---- AWG Spectral Response ---- */
    printf("AWG spectral response (1000 × 80 points):\n");
    awg_params_t awg = {
        .num_array_waveguides = 80,
        .waveguide_pitch_um = 10.0,
        .slab_radius_um = 5000.0,
        .length_increment_um = 32.0,
        .n_eff = 1.45,
        .grating_order = 30,
        .num_output_ports = 8
    };
    double aw_wls[80], aw_resp[80];
    for (int i = 0; i < 80; i++) aw_wls[i] = 1547.0 + i * 0.1;

    t0 = clock();
    for (int k = 0; k < 1000; k++) {
        awg_spectral_response(&awg, 4, aw_wls, 80, aw_resp);
    }
    t1 = clock();
    printf("  Time: %.2f ms (%.0f spectra/sec)\n",
           time_diff_sec(t0, t1) * 1000.0,
           1000.0 / time_diff_sec(t0, t1));

    /* ---- RWA Solver ---- */
    printf("RWA solver (50-node mesh, 16 wavelengths, 100 requests):\n");
    wdm_network_state_t net;
    int adj[RWA_MAX_NODES][RWA_MAX_NODES] = {{0}};
    /* Build a simple ring topology */
    int n_nodes = 50;
    for (int i = 0; i < n_nodes; i++) {
        adj[i][(i+1) % n_nodes] = i;
        adj[(i+1) % n_nodes][i] = i;
    }

    t0 = clock();
    for (int trial = 0; trial < 100; trial++) {
        rwa_init_network(&net, n_nodes, adj, n_nodes, 16);
        for (int r = 0; r < 100; r++) {
            int src = r % n_nodes;
            int dst = (src + 2) % n_nodes;
            int id = rwa_add_request(&net, src, dst, 1);
            int route[] = {src, (src+1) % n_nodes, dst};
            rwa_set_route(&net, id, route, 2);
        }
        rwa_solve_static(&net, 0, 12345 + trial);
    }
    t1 = clock();
    printf("  Time: %.2f ms (%.0f networks/sec)\n",
           time_diff_sec(t0, t1) * 1000.0,
           100.0 / time_diff_sec(t0, t1));

    printf("\nBenchmarks complete.\n");
    return 0;
}
