/** @file bench_edfa.c - Performance benchmark for EDFA simulation */
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "../include/optical_amplifier.h"
#include "../include/edfa.h"
int main(void) {
    EDFAParams ep; OAOperPoint op; EDFAResult r;
    int i, N = 1000;
    clock_t start, end;
    edfa_params_init_booster(&ep);
    memset(&op, 0, sizeof(op));
    op.input_power_w = 0.00001;
    op.signal_wavelength = 1550e-9;
    op.pump_power_w = 0.2;
    op.pump_wavelength = 980e-9;
    op.temperature_k = OA_T0;
    op.pump_dir = OA_PUMP_FORWARD;
    start = clock();
    for (i = 0; i < N; i++) edfa_simulate(&ep, &op, &r);
    end = clock();
    double ms = 1000.0 * (double)(end - start) / CLOCKS_PER_SEC;
    printf("EDFA benchmark: %d simulations in %.1f ms (%.2f us/sim)\n",
        N, ms, ms * 1000.0 / N);
    return 0;
}
