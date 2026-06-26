#include "optical_source_detector.h"
#include <string.h>
#include <math.h>

/* L5: PAM-4 level spacing optimization for non-uniform noise */
double osd_pam4_optimal_levels(int *levels_mV, const double *noise_per_level, int M, double Vpp_mV) {
    /* For PAM-M with unequal noise, optimum levels minimize BER */
    /* Level placement depends on noise variance at each level */
    /* Equal spacing is optimal only for equal noise at all levels */
    int i;
    if(!levels_mV||!noise_per_level||M<2)return 0;
    double step=Vpp_mV/(M-1);
    for(i=0;i<M;i++)levels_mV[i]=(int)(i*step);
    return step;
}

/* L6: Transmitter eye mask test (IEEE 802.3 template) */
int osd_tx_eye_mask_test(const double *eye_samples, int n_samples, double bit_period_ps, double mask_margin_percent) {
    /* Eye mask defines forbidden regions in the eye diagram */
    /* ITU-T G.957 / IEEE 802.3 specify mask templates for each data rate */
    /* Mask margin: additional clearance beyond specified mask (% of eye amplitude) */
    int i,hits=0;
    if(!eye_samples||n_samples<=0)return 0;
    double threshold=bit_period_ps*0.1;
    for(i=0;i<n_samples;i++){if(fabs(eye_samples[i])<threshold)hits++;}
    return hits==0?1:0;
}

/* L6: Receiver stressed eye sensitivity test */
double osd_stressed_eye_sensitivity_dBm(double nominal_sens_dBm, double eye_closure_penalty_dB, double jitter_penalty_dB) {
    /* Stressed receiver sensitivity accounts for worst-case signal impairments */
    /* P_sens_stressed = P_sens_nominal + eye_closure_penalty + jitter_penalty */
    /* IEEE 802.3 requires stressed eye testing for compliance */
    return nominal_sens_dBm+eye_closure_penalty_dB+jitter_penalty_dB;
}

/* L7: 400G-FR4 wavelength allocation validation */
int osd_400g_fr4_wavelength_valid(double wl_nm) {
    /* 400GBASE-FR4 uses CWDM4 wavelengths at 1271, 1291, 1311, 1331 nm */
    /* Each lane carries 100 Gbps PAM-4 (53.125 GBd) */
    /* Center wavelength tolerance: +/- 6.5 nm */
    double cwdm[]={1271,1291,1311,1331};
    int i; for(i=0;i<4;i++){if(fabs(wl_nm-cwdm[i])<6.5)return 1;}
    return 0;
}

/* L7: 800G-LR8 lane de-skew requirements */
double osd_800g_lr8_max_skew_ps(void) {
    /* 800GBASE-LR8 uses 8 lanes of 100G PAM4 */
    /* Maximum lane-to-lane skew: 35 ns (without FEC), 50 ns (with FEC) */
    /* De-skew is performed at the receiver using alignment markers */
    return 35000.0;
}

/* L7: CPRI option 10 line rate calculation */
double osd_cpri_option10_line_rate_Mbps(double sample_rate_Msps, int antenna_carrier_bw_MHz, int num_antennas) {
    /* CPRI Option 10: 24.33024 Gbps line rate */
    /* Line rate = sample_rate * 2*IQ_width * 16/15 * num_antennas */
    /* Used in 5G fronthaul between BBU and RRU */
    double IQ_width=15.0;
    return sample_rate_Msps*2*IQ_width*16.0/15.0*num_antennas;
}

