/**
 * demo_wdm_spectrum.c — WDM Spectrum Visualization (L7)
 *
 * Generates CSV data for visualizing WDM spectral components:
 *   - DWDM channel grid in the C-band
 *   - Mux/Demux passband overlay (Gaussian and flat-top)
 *   - FBG add-drop filter response
 *
 * Output: CSV data to stdout, suitable for plotting with
 * gnuplot, Python/matplotlib, or Excel.
 */
#include <stdio.h>
#include <math.h>
#include "wdm_types.h"
#include "wdm_mux_demux.h"
#include "wdm_fbg.h"

int main(void)
{
    printf("freq_thz,wl_nm,ch_num,gaussian_db,flat_top_db,fbg_refl\n");

    /* DWDM channels from 191.0 to 196.0 THz */
    double f_start = 191.0;
    double f_end   = 196.0;
    int n_steps    = 1000;

    /* Reference FBG for channel 34 */
    fbg_params_t fbg = {
        .type = FBG_TYPE_UNIFORM,
        .apod_type = FBG_APOD_GAUSSIAN,
        .bragg_wl_nm = 1550.116,
        .grating_period_nm = 535.6,
        .grating_length_mm = 8.0,
        .n_eff = 1.447,
        .delta_n_ac = 2.0e-4
    };

    double spacing_thz = 0.100; /* 100 GHz */

    for (int i = 0; i <= n_steps; i++) {
        double f_thz = f_start + (f_end - f_start) * i / n_steps;
        double wl_nm = wdm_freq_to_wavelength(f_thz);

        /* ITU-T channel number */
        int ch = wdm_itu_channel_number(f_thz, spacing_thz);
        double ch_center = wdm_itu_dwdm_channel_freq(ch, spacing_thz);
        double offset = f_thz - ch_center;

        /* Passband models */
        double gauss = wdm_gaussian_passband(offset * 1000.0, 50.0, 5.0);
        double flat  = wdm_supergaussian_passband(offset * 1000.0, 50.0, 3, 5.0);

        /* FBG reflectivity */
        double wl_arr[1] = { wl_nm };
        double refl_arr[1] = { 0.0 };
        fbg_reflection_spectrum_uniform(&fbg, wl_arr, 1, refl_arr);

        printf("%.6f,%.4f,%d,%.2f,%.2f,%.6f\n",
               f_thz, wl_nm, ch, gauss, flat, refl_arr[0]);
    }

    return 0;
}
