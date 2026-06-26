/**
 * @file example_raman.c
 * @brief Raman amplifier design and simulation example
 *
 * Demonstrates distributed Raman amplification for a long-haul
 * fiber span: on-off gain, effective noise figure, pump depletion,
 * and double Rayleigh backscattering.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "../include/optical_amplifier.h"
#include "../include/raman_amplifier.h"

int main(void)
{
    RamanAmplifierParams raman;
    OAOperPoint op;
    RamanResult result;

    printf("==================================================\n");
    printf("  Raman Amplifier Example\n");
    printf("  Reference: Islam, IEEE JSTQE 2002\n");
    printf("==================================================\n\n");

    /* Initialize a distributed Raman amplifier in SMF-28 */
    raman_params_init_smf80(&raman);
    printf("Raman Amplifier Configuration:\n");
    printf("  Fiber type: SMF-28\n");
    printf("  Fiber length: %.0f km\n", raman.fiber_length / 1000.0);
    printf("  Pump wavelength: %.0f nm\n",
        raman.pump_wavelength * 1e9);
    printf("  Pump power: %.1f W\n", raman.pump_power_w);
    printf("  Raman shift: %.1f THz\n", raman.raman_shift_thz);
    printf("  Peak g_R: %.2e m/W\n", raman.peak_gain_coeff);
    printf("  A_eff: %.1f um^2\n\n", raman.a_eff * 1e12);

    /* Set operating point */
    memset(&op, 0, sizeof(op));
    op.input_power_w = 0.001;
    op.signal_wavelength = 1550e-9;
    op.pump_power_w = raman.pump_power_w;
    op.temperature_k = OA_T0;

    printf("Operating Point:\n");
    printf("  Signal power: %.0f dBm (%.3f mW)\n",
        10.0 * log10(op.input_power_w * 1000.0),
        op.input_power_w * 1000.0);
    printf("  Signal wavelength: %.0f nm\n",
        op.signal_wavelength * 1e9);
    printf("  Pump direction: Backward (counter-propagating)\n\n");

    /* Compute analytic on-off gain */
    {
        double alpha_p = raman.fiber_loss_db_per_km
            / (4.3429 * 1000.0);
        double gR = raman_gain_coefficient(
            (OA_C_LIGHT / raman.pump_wavelength
             - OA_C_LIGHT / op.signal_wavelength) * 1e-12,
            raman.peak_gain_coeff,
            raman.raman_shift_thz,
            raman.gain_fwhm_thz);
        double Goff = raman_on_off_gain_db_analytic(
            gR, raman.pump_power_w, raman.a_eff,
            alpha_p, raman.fiber_length);
        double Leff = raman_effective_length(
            alpha_p, raman.fiber_length);

        printf("Analytic Results (no pump depletion):\n");
        printf("  ---------------------------\n");
        printf("  Raman gain coeff:  %.2e m/W\n", gR);
        printf("  Effective length:  %.1f km\n", Leff / 1000.0);
        printf("  On-off gain:       %.1f dB\n", Goff);
        printf("  Fiber loss:        %.1f dB\n",
            raman.fiber_loss_signal_db_per_km
            * raman.fiber_length / 1000.0);
        printf("  Net gain:          %.1f dB\n",
            Goff - raman.fiber_loss_signal_db_per_km
            * raman.fiber_length / 1000.0);
        printf("  ---------------------------\n\n");
    }

    /* Numerical simulation */
    if (raman_simulate(&raman, &op, &result) == 0) {
        printf("Numerical Simulation Results:\n");
        printf("  ---------------------------\n");
        printf("  On-off gain:      %.1f dB\n",
            result.on_off_gain_db);
        printf("  Net gain:         %.1f dB\n",
            result.net_gain_db);
        printf("  Output power:     %.1f dBm\n",
            result.output_signal_power_dbm);
        printf("  Eff. Noise Figure: %.1f dB\n",
            result.noise_figure_effective_db);
        printf("  DRS crosstalk:    %.1f dB\n",
            result.double_rayleigh_crosstalk_db);
        printf("  Residual pump:    %.1f mW\n",
            result.residual_pump_mw);
        printf("  ---------------------------\n\n");

        printf("Interpretation:\n");
        printf("  - Distributed Raman provides gain distributed\n");
        printf("    along the fiber, improving the effective NF.\n");
        printf("  - Counter-pumping minimizes pump noise transfer.\n");
        printf("  - DRS crosstalk limits maximum usable Raman gain\n");
        printf("    to typically < 20 dB.\n");
    }

    /* Compare SMF vs DCF Raman efficiency */
    {
        RamanAmplifierParams dcf_raman;
        double alpha_smf, alpha_dcf;
        double gR = RAMAN_GAIN_COEFF_SILICA;
        double eff_smf, eff_dcf;

        raman_params_init_dcf(&dcf_raman);

        eff_smf = raman_gain_efficiency(gR, SMF28_A_EFF);
        eff_dcf = raman_gain_efficiency(gR, dcf_raman.a_eff);

        printf("\nRaman Efficiency Comparison:\n");
        printf("  SMF-28: gamma_R = %.3e 1/(W*m)\n", eff_smf);
        printf("  DCF:    gamma_R = %.3e 1/(W*m)\n", eff_dcf);
        printf("  Ratio DCF/SMF = %.1fx\n", eff_dcf / eff_smf);
        printf("  -> DCF provides higher Raman efficiency\n");
        printf("     due to smaller effective area.\n");
    }

    printf("\n==================================================\n");
    printf("  Example completed successfully.\n");
    printf("==================================================\n");

    return 0;
}
