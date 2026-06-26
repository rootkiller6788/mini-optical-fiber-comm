#include "optical_source_detector.h"
#include <stdio.h>
#include <string.h>

int main(void) {
    printf("=== Optical Link Budget Example ===

");

    osd_link_budget_t link;
    memset(&link,0,sizeof(link));
    osd_link_budget_init(&link);

    link.tx_power_dbm = 3.0;
    link.tx_wavelength_nm = 1550.0;
    link.tx_spectral_width_nm = 0.1;
    link.tx_rise_time_ps = 30.0;
    link.fiber_length_km = 80.0;
    link.fiber_attenuation_db_km = 0.20;
    link.fiber_dispersion_ps_nm_km = 17.0;
    link.connector_loss_db = 1.0;
    link.splice_loss_db = 0.5;
    link.rx_sensitivity_dbm = -20.0;
    link.rx_rise_time_ps = 25.0;
    link.aging_margin_db = 2.0;
    link.repair_margin_db = 1.0;
    link.total_passive_loss_db = link.connector_loss_db + link.splice_loss_db;

    double loss = osd_link_total_loss(&link);
    double Prx = osd_received_power(&link);
    link.dispersion_penalty_db = osd_dispersion_penalty_db(
        10.0, link.fiber_dispersion_ps_nm_km,
        link.fiber_length_km, link.tx_spectral_width_nm);
    link.total_penalty_db = osd_link_total_penalty(&link);
    double margin = osd_link_power_margin(&link);
    double tsys = osd_system_rise_time(link.tx_rise_time_ps,
        osd_fiber_dispersion_broadening(link.fiber_dispersion_ps_nm_km,
            link.fiber_length_km, link.tx_spectral_width_nm),
        link.rx_rise_time_ps);
    double max_br = osd_max_bitrate_nrz(tsys);

    printf("Link Parameters:
");
    printf("  Tx power: %.1f dBm
", link.tx_power_dbm);
    printf("  Distance: %.0f km
", link.fiber_length_km);
    printf("  Fiber loss: %.2f dB
", loss);
    printf("  Received power: %.2f dBm
", Prx);
    printf("  Dispersion penalty: %.2f dB
", link.dispersion_penalty_db);
    printf("  Total penalty: %.2f dB
", link.total_penalty_db);
    printf("  Power margin: %.2f dB
", margin);
    printf("  System rise time: %.1f ps
", tsys);
    printf("  Max NRZ bitrate: %.1f Gbps
", max_br);
    printf("  Link feasible: %s
", margin > 0 ? "YES" : "NO");

    printf("
Distance Sweep:
");
    printf("%-12s %10s %10s %10s
", "L(km)", "Loss(dB)", "Prx(dBm)", "Margin(dB)");
    int i;
    for (i = 1; i <= 10; i++) {
        link.fiber_length_km = i * 20.0;
        double l = osd_link_total_loss(&link);
        double p = osd_received_power(&link);
        double m = osd_link_power_margin(&link);
        printf("%-12.0f %10.2f %10.2f %10.2f
", link.fiber_length_km, l, p, m);
    }

    return 0;
}
