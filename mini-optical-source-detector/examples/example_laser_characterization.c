#include "optical_source_detector.h"
#include <stdio.h>
#include <string.h>

int main(void) {
    osd_laser_diode_t dfb, fp, vcsel;
    memset(&dfb,0,sizeof(dfb)); memset(&fp,0,sizeof(fp)); memset(&vcsel,0,sizeof(vcsel));

    osd_laser_init(&dfb, OSD_SOURCE_LD_DFB, 1550.0);
    osd_laser_init(&fp, OSD_SOURCE_LD_FP, 1310.0);
    osd_laser_init(&vcsel, OSD_SOURCE_LD_VCSEL, 850.0);

    printf("=== Laser Characterization Example ===

");
    printf("%-12s %10s %10s %10s %10s
", "Type", "Ith(mA)", "Slope(W/A)", "Pout(mW)", "BW(GHz)");
    printf("%-12s %10.2f %10.3f %10.2f %10.1f
", "DFB 1550nm",
           dfb.threshold_current_ma, dfb.slope_efficiency_w_a, dfb.output_power_mw, dfb.modulation_bw_ghz);
    printf("%-12s %10.2f %10.3f %10.2f %10.1f
", "FP 1310nm",
           fp.threshold_current_ma, fp.slope_efficiency_w_a, fp.output_power_mw, fp.modulation_bw_ghz);
    printf("%-12s %10.2f %10.3f %10.2f %10.1f
", "VCSEL 850nm",
           vcsel.threshold_current_ma, vcsel.slope_efficiency_w_a, vcsel.output_power_mw, vcsel.modulation_bw_ghz);

    printf("
L-I Characteristics for DFB laser:
");
    printf("%-10s %10s
", "I(mA)", "P(mW)");
    double Ith = dfb.threshold_current_ma;
    int i;
    for (i = 0; i <= 10; i++) {
        double I = Ith * (0.5 + i * 0.3);
        double P = osd_laser_output_power(&dfb, I);
        printf("%-10.1f %10.2f
", I, P);
    }

    printf("
Temperature sweep (DFB at 2x Ith):
");
    printf("%-10s %10s %10s
", "T(C)", "Ith(mA)", "Pout(mW)");
    for (i = 0; i <= 6; i++) {
        double Tc = 25.0 + i * 10.0;
        double Ith_T = osd_laser_threshold_vs_temp(&dfb, Tc);
        double P_T = osd_laser_output_power(&dfb, Ith_T * 2.0);
        printf("%-10.0f %10.2f %10.2f
", Tc, Ith_T, P_T);
    }

    return 0;
}
