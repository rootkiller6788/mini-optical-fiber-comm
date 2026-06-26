/**
 * @file example_awg_demux.c
 * @brief End-to-end: AWG demultiplexer design for 8-channel WDM (L6)
 *
 * Demonstrates: AWG synthesis from channel count/spacing,
 * grating order selection, Rowland circle geometry, and
 * channel wavelength mapping.
 */

#include <math.h>
#include <stdio.h>
#include "photonic_defs.h"
#include "photonic_design.h"

int main(void) {
    printf("=== AWG Demultiplexer Design: 8ch DWDM ===\n\n");
    photonic_awg_t awg = photonic_design_awg(8, 1.6, 1550.0, 2.8, 2.8, 4.2);
    printf("AWG Parameters:\n");
    printf("  Channels: %u x %.1fnm spacing\n", awg.n_channels, awg.channel_spacing_nm);
    printf("  Center: %.2f nm\n", awg.center_wavelength_nm);
    printf("  FSR: %.1f nm\n", awg.fsr_nm);
    printf("  Grating order m: %u\n", awg.grating_order);
    printf("  Array waveguides: %u\n", awg.n_array_wgs);
    printf("  Delta_L: %.2f um\n", awg.delta_L_um);
    printf("  Rowland radius: %.0f um\n", awg.roland_radius_um);
    printf("  IL: %.1f dB, XT: %.1f dB\n", awg.insertion_loss_db, awg.crosstalk_db);

    printf("\nChannel Mapping (output waveguide -> wavelength):\n");
    for (uint32_t ch = 0; ch < awg.n_channels; ch++) {
        double wl = awg.center_wavelength_nm +
                    (double)((int)ch - (int)(awg.n_channels/2)) * awg.channel_spacing_nm;
        double freq = PHOTONIC_C0 / (wl * 1e-9) * 1e-12;
        printf("  Ch%u: %.2f nm (%.1f THz)\n", ch, wl, freq);
    }

    printf("\nInsertion Loss per Channel:\n");
    for (uint32_t ch = 0; ch < awg.n_channels; ch++) {
        double offset = fabs((double)((int)ch - (int)(awg.n_channels/2)));
        double il = awg.insertion_loss_db + offset * awg.non_uniformity_db / awg.n_channels;
        printf("  Ch%u: %.2f dB\n", ch, il);
    }
    printf("\n=== Complete ===\n");
    return 0;
}
