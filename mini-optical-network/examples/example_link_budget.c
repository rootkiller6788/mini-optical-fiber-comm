#include <stdio.h>
#include <stdlib.h>
#include "../include/optical_link_budget.h"

int main(void) {
    printf("=== Optical Link Budget Example ===
");
    
    double launch_dbm = 3.0;
    double rx_sens = -28.0;
    double alpha = 0.22;
    double max_km = compute_max_reach_km(launch_dbm, rx_sens, alpha, 0.1, 4, 3.0);
    printf("Max reach at %.2f dB/km: %.1f km
", alpha, max_km);
    
    double osnr = compute_osnr_per_channel_dbm(3.0, 22.0, 5.0, 8, 0.1);
    printf("OSNR after 8 spans: %.1f dB
", osnr);
    
    modulation_scheme_t mod;
    modulation_scheme_init(&mod, MODULATION_QPSK);
    modulation_scheme_print(&mod);
    
    double ber_1e3 = q_factor_to_ber(3.09);
    printf("BER at Q=3.09 (OOK): %.2e
", ber_1e3);
    
    double ber_1e15 = q_factor_to_ber(8.0);
    printf("BER at Q=8.0: %.2e
", ber_1e15);
    
    double phi_nl = compute_nonlinear_phase_shift(1.3, 0.002, 20.0);
    printf("Nonlinear phase shift: %.4f rad
", phi_nl);
    
    double fwm = compute_fwm_efficiency(100.0, 17.0, 1550.0, 0.22);
    printf("FWM efficiency: %.6f
", fwm);
    return 0;
}
