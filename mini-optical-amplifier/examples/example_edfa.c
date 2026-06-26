/**
 * @file example_edfa.c
 * @brief End-to-end EDFA simulation example
 *
 * Demonstrates: EDFA gain, noise figure, OSNR, pump configurations.
 * Simulates a C-band EDFA with 980 nm forward pumping.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "../include/optical_amplifier.h"
#include "../include/edfa.h"
#include "../include/ase_noise.h"

int main(void)
{
    EDFAParams edfa;
    OAOperPoint op;
    EDFAResult result;

    printf("==================================================\n");
    printf("  EDFA Simulation Example\n");
    printf("  Reference: Giles & Desurvire, JLT 1991\n");
    printf("==================================================\n\n");

    /* Initialize a booster EDFA */
    edfa_params_init_booster(&edfa);
    printf("EDFA Configuration:\n");
    printf("  Fiber length: %.1f m\n", edfa.fiber_length);
    printf("  Er concentration: %.0f ppm\n", edfa.er_concentration_ppm);
    printf("  Core diameter: %.1f um\n", edfa.core_diameter_um);
    printf("  Pump type: %s\n\n",
        edfa.pump_type == EDFA_PUMP_980NM ? "980 nm" : "1480 nm");

    /* Set operating point */
    memset(&op, 0, sizeof(op));
    op.input_power_dbm = -20.0;
    op.input_power_w = pow(10.0, (-20.0 - 30.0) / 10.0);
    op.signal_wavelength = 1550e-9;
    op.pump_power_mw = 200.0;
    op.pump_power_w = 0.2;
    op.pump_wavelength = 980e-9;
    op.temperature_k = 295.0;
    op.pump_dir = OA_PUMP_FORWARD;
    op.num_channels = 1;

    printf("Operating Point:\n");
    printf("  Input power: %.1f dBm (%.3e W)\n",
        op.input_power_dbm, op.input_power_w);
    printf("  Signal wavelength: %.0f nm\n",
        op.signal_wavelength * 1e9);
    printf("  Pump power: %.0f mW @ %.0f nm\n",
        op.pump_power_mw, op.pump_wavelength * 1e9);
    printf("  Temperature: %.1f K\n\n", op.temperature_k);

    /* Simulate */
    if (edfa_simulate(&edfa, &op, &result) == 0) {
        printf("Simulation Results:\n");
        printf("  ---------------------------\n");
        printf("  Gain:              %.2f dB\n",
            result.total_gain_db);
        printf("  Output power:      %.2f dBm\n",
            result.output_signal_power_dbm);
        printf("  Noise Figure:      %.2f dB\n",
            result.noise_figure_db);
        printf("  OSNR (0.1 nm):     %.2f dB\n",
            result.osnr_01nm_db);
        printf("  Avg. Inversion:    %.3f\n",
            result.avg_inversion);
        printf("  PCE:               %.1f %%\n",
            result.power_conversion_efficiency * 100.0);
        printf("  Residual pump:     %.2f mW\n",
            result.residual_pump_mw);
        printf("  ---------------------------\n\n");

        /* Physical interpretation */
        printf("Physical Interpretation:\n");
        printf("  - Gain of %.1f dB is typical for a booster EDFA.\n",
            result.total_gain_db);
        printf("  - NF of %.1f dB is near the quantum limit (3.0 dB)\n",
            result.noise_figure_db);
        printf("    for 980 nm pumping with high inversion.\n");
        printf("  - The 980 nm pump provides nearly complete\n");
        printf("    population inversion (n2 = %.3f).\n",
            result.avg_inversion);
        printf("  - Power conversion efficiency reflects the\n");
        printf("    quantum defect: 980/1550 = %.1f%% theoretical max.\n\n",
            980.0/1550.0*100.0);
    } else {
        printf("Simulation failed!\n");
        return 1;
    }

    /* Compare forward vs backward pumping */
    printf("Comparing Pump Configurations:\n");
    printf("  Direction   | Gain (dB) | NF (dB) | Residual (mW)\n");
    printf("  ------------|-----------|---------|--------------\n");

    {
        int dir;
        const char* dir_names[] = {"Forward", "Backward", "Bidirectional"};
        for (dir = OA_PUMP_FORWARD; dir <= OA_PUMP_BIDIRECTIONAL; dir++) {
            op.pump_dir = (OAPumpDirection)dir;
            if (edfa_simulate(&edfa, &op, &result) == 0) {
                printf("  %-11s | %8.1f | %6.1f  | %11.2f\n",
                    dir_names[dir], result.total_gain_db,
                    result.noise_figure_db, result.residual_pump_mw);
            }
        }
    }

    printf("\nObservation: Backward pumping typically yields\n");
    printf("higher gain because the pump and signal counter-propagate,\n");
    printf("maintaining higher inversion where the signal is strongest.\n");

    printf("\n==================================================\n");
    printf("  Example completed successfully.\n");
    printf("==================================================\n");

    return 0;
}
