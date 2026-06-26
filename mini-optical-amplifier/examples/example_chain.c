/**
 * @file example_chain.c
 * @brief DWDM amplifier chain design example
 *
 * Demonstrates: cascaded EDFA chain modeling, OSNR evolution,
 * optimal launch power, gain ripple accumulation, and
 * submarine cable system design.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "../include/optical_amplifier.h"
#include "../include/amplifier_chain.h"
#include "../include/ase_noise.h"

int main(void)
{
    OAChain chain;
    double launch_power_dbm;
    double osnr, margin;

    printf("==================================================\n");
    printf("  DWDM Amplifier Chain Design Example\n");
    printf("  Reference: Agrawal Ch.7; ITU-T G.692\n");
    printf("==================================================\n\n");

    /* Design a 10-span terrestrial link */
    printf("Terrestrial DWDM Link (10 x 80 km spans):\n");
    printf("------------------------------------------\n");

    oa_chain_init_uniform(&chain, 10, 80.0, 0.22);
    oa_chain_set_amplifiers(&chain, OA_TYPE_EDFA, 18.0, 0);
    chain.channel_power_launch_dbm = 0.0;
    chain.num_channels = 80;
    chain.bit_rate_gbps = 100.0;

    oa_chain_print_summary(&chain);
    printf("\n");

    /* OSNR analysis */
    printf("OSNR Analysis:\n");
    {
        double p_test;
        for (p_test = -5.0; p_test <= 5.0; p_test += 2.5) {
            osnr = oa_chain_osnr_cascade(&chain, p_test);
            printf("  Launch power: %+4.1f dBm/ch -> OSNR: %.1f dB\n",
                p_test, osnr);
        }
    }

    /* Optimal launch power */
    {
        double optimal_osnr;
        launch_power_dbm = oa_chain_optimal_launch_power(
            &chain, 0.01, &optimal_osnr);

        printf("\nOptimal Launch Power:\n");
        printf("  P_launch_opt = %.1f dBm/ch\n", launch_power_dbm);
        printf("  OSNR at optimum = %.1f dB\n", optimal_osnr);
        printf("  Explanation: Lower power -> more ASE noise.\n");
        printf("               Higher power -> more nonlinear penalty.\n");
        printf("               Optimal power balances these effects.\n");
    }

    /* Required OSNR for 100G QPSK */
    {
        double osnr_req = osnr_required_for_ber(
            1e-3, OA_OSNR_REF_BW_HZ, 32e9);
        margin = oa_chain_system_margin(
            &chain, launch_power_dbm, 10.0 * log10(osnr_req));

        printf("\nSystem Margin:\n");
        printf("  Required OSNR (BER=1e-3): %.1f dB\n",
            10.0 * log10(osnr_req));
        printf("  System margin: %.1f dB\n", margin);
        if (margin > 3.0)
            printf("  Status: Healthy margin (>3 dB)\n");
        else if (margin > 0.0)
            printf("  Status: Marginal (0-3 dB)\n");
        else
            printf("  Status: FAIL - negative margin!\n");
    }

    /* Maximum reach */
    {
        double osnr_req = 15.0; /* Typical for 100G DP-QPSK with SD-FEC */
        double max_km = oa_chain_maximum_reach(
            &chain, osnr_req, launch_power_dbm);
        printf("\nMaximum Reach:\n");
        printf("  For OSNR >= %.0f dB: %.0f km\n", osnr_req, max_km);
    }

    /* Gain ripple accumulation */
    {
        printf("\nGain Ripple Accumulation:\n");
        printf("  Per-amplifier ripple | After 5 amps | After 10 amps | After 20 amps\n");
        printf("  ---------------------|---------------|----------------|--------------\n");
        double ripples[] = {0.2, 0.5, 1.0};
        int r;
        for (r = 0; r < 3; r++) {
            printf("  %19.1f dB | %11.1f dB | %12.1f dB | %12.1f dB\n",
                ripples[r],
                oa_chain_gain_ripple_accumulation(ripples[r], 5),
                oa_chain_gain_ripple_accumulation(ripples[r], 10),
                oa_chain_gain_ripple_accumulation(ripples[r], 20));
        }
        printf("  -> Ripple accumulates linearly with number of amplifiers.\n");
        printf("     Gain flattening filters are essential for long chains.\n");
    }

    /* Transient analysis */
    {
        printf("\nChannel Add/Drop Transient:\n");
        double resp_time, excursion;
        excursion = oa_chain_transient_excursion_db(
            80, 40, 3.0, 10.0, &resp_time);
        printf("  Drop 40 of 80 channels:\n");
        printf("    Surviving channel power excursion: %.1f dB\n",
            excursion);
        printf("    Chain response time: %.1f ms\n", resp_time);
        printf("  -> Fast gain control needed for ROADM networks.\n");
    }

    /* Cost optimization */
    {
        int opt_spans = oa_chain_optimum_num_spans(
            1000.0, 120.0, 60.0, 50000.0, 200.0);
        printf("\nTechno-Economic Optimization:\n");
        printf("  1000 km link, cost/amp=$50k, cost/fiber-km=$200:\n");
        printf("  Optimal number of spans: %d\n", opt_spans);
        printf("  Average span length: %.0f km\n",
            1000.0 / (double)opt_spans);
    }

    printf("\n==================================================\n");
    printf("  Submarine Cable Link Reference:\n");
    printf("  Typical transatlantic: 6000 km, ~100 spans\n");
    printf("  Span length: 45-80 km, EDFA gain: 10-18 dB\n");
    printf("  Total capacity: >100 Tbps (SDM)\n");
    printf("==================================================\n");

    return 0;
}
