/**
 * fiber_bench.c — Performance benchmarks for mini-optical-fiber
 *
 * Measures throughput of key algorithms:
 *   - SSFM propagation (NLSE solver)
 *   - FFT
 */
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include "../include/fiber_types.h"
#include "../include/fiber_propagation.h"

int main(void) {
    printf("=== mini-optical-fiber benchmarks ===\n");

    int N = 16384;
    OpticalSignal *sig = optical_signal_alloc(N, 400.0);
    optical_signal_set_sech(sig, 1.0, 5.0, 1550.0);

    NLSEContext *ctx = nlse_context_alloc(0.2, 17.0, 0.06, 1.3, 1.0, 0.1);
    FFTWorkspace *ws = fft_workspace_alloc(N, sig->dt);

    clock_t start = clock();
    for (int i = 0; i < 10; i++)
        nlse_propagate(ctx, sig, ws);
    clock_t end = clock();

    double elapsed = (double)(end - start) / CLOCKS_PER_SEC;
    printf("SSFM (10× prop, N=%d): %.3f s (%.1f ms/step)\n",
           N, elapsed, elapsed * 100.0 / (10.0 * (double)ctx->N_steps));
    printf("Effective: %.1f M samples/s\n",
           (double)N * 10.0 * (double)ctx->N_steps / elapsed / 1e6);

    fft_workspace_free(ws);
    nlse_context_free(ctx);
    optical_signal_free(sig);

    printf("Benchmarks complete.\n");
    return 0;
}
