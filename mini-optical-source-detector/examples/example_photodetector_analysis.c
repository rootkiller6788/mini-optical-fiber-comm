#include "optical_source_detector.h"
#include <stdio.h>
#include <string.h>

int main(void) {
    osd_pin_detector_t pin;
    osd_apd_t apd;
    memset(&pin,0,sizeof(pin)); memset(&apd,0,sizeof(apd));

    osd_pin_init(&pin, OSD_DETECTOR_PIN_INGAAS, 1550.0);
    osd_apd_init(&apd, OSD_DETECTOR_APD_INGAAS, 1550.0);

    printf("=== Photodetector Analysis Example ===

");
    printf("PIN Detector (InGaAs, 1550nm):
");
    printf("  Responsivity: %.3f A/W
", pin.responsivity_a_w);
    printf("  Dark current: %.1f nA
", pin.dark_current_na);
    printf("  Bandwidth: %.1f GHz
", pin.bandwidth_3db_ghz);

    printf("
APD Detector (InGaAs, 1550nm):
");
    printf("  Gain M = %.1f
", apd.gain_m);
    printf("  Excess noise F(M) = %.2f
", apd.excess_noise_factor);
    printf("  k_eff = %.2f
", apd.k_eff);
    printf("  GBW product: %.1f GHz
", apd.gain_bandwidth_product_ghz);

    printf("
Sensitivity vs BER (PIN, 10 Gbps):
");
    printf("%-12s %10s
", "BER", "Sens(dBm)");
    double bers[] = {1e-6, 1e-9, 1e-12, 1e-15};
    int i;
    for (i = 0; i < 4; i++) {
        osd_noise_model_t nm;
        memset(&nm,0,sizeof(nm));
        osd_noise_model_init(&nm, 1e-6, pin.responsivity_a_w,
                             pin.dark_current_na*1e-9, 1.0, 1.0,
                             10e9, pin.load_resistance_ohm, 300.0);
        double sens = osd_receiver_sensitivity(&nm, bers[i]);
        printf("%-12.0e %10.2f
", bers[i], sens);
    }

    printf("
APD SNR vs Gain (P_in = -30 dBm, 10 Gbps):
");
    printf("%-10s %10s %10s
", "Gain M", "SNR(dB)", "F(M)");
    double M;
    for (M = 2.0; M <= 20.0; M += 2.0) {
        double F = osd_apd_excess_noise(M, apd.k_eff);
        osd_noise_model_t nm;
        memset(&nm,0,sizeof(nm));
        osd_noise_model_init(&nm, 1e-6, apd.responsivity_m1_a_w,
                             apd.dark_current_total_na*1e-9, M, F,
                             10e9, 50.0, 300.0);
        printf("%-10.0f %10.2f %10.2f
", M, nm.snr_electrical_db, F);
    }

    return 0;
}
