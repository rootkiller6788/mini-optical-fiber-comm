#include "optical_source_detector.h"
#include <string.h>
#include <math.h>
#include <stdint.h>

/* L7: 100GBASE-CWDM4 wavelength grid check */
int osd_100g_cwdm4_wavelength_check(double wl_nm) {
    double lanes[]={1271,1291,1311,1331}; int i;
    for(i=0;i<4;i++){if(fabs(wl_nm-lanes[i])<6.5)return 1;} return 0;
}

/* L7: 400GBASE-FR4 per-lane rate check */
double osd_400g_fr4_lane_rate_Gbps(void) {
    return 53.125; /* 100G PAM4/lane, 4 lanes */
}

/* L7: SFP28 power class (I/II) current limit */
double osd_sfp28_max_current_mA(int power_class) {
    return power_class==1?300:500;
}

/* L7: QSFP28 total power consumption limit */
double osd_qsfp28_max_power_W(void) {
    return 3.5;
}

/* L7: QSFP-DD power class limits */
double osd_qsfp_dd_max_power_W(int class_id) {
    double limits[]={0,12,14,16,20,24,28};
    if(class_id<0||class_id>6)return 0; return limits[class_id];
}

/* L7: OSFP module power class */
double osd_osfp_max_power_W(int class_id) {
    double limits[]={0,14,16,18,21,24,28};
    if(class_id<0||class_id>6)return 0; return limits[class_id];
}

/* L7: CFP2 maximum power consumption */
double osd_cfp2_max_power_W(void) {
    return 12;
}

/* L7: IEEE 802.3 FEC coding gain (RS-FEC vs no FEC) */
double osd_rs_fec_coding_gain_dB(double pre_fec_ber) {
    if(pre_fec_ber>=0.01)return 0; return 6.0;
}

/* L8: OFC FEC threshold (concatenated FEC for submarine) */
double osd_ofc_fec_threshold_ber(void) {
    return 0.02;
}

/* L8: OIF 400ZR implementation agreement minimum OSNR */
double osd_400zr_min_osnr_dB(double Baud_GBd) {
    return 24+10*log10(Baud_GBd/60);
}

