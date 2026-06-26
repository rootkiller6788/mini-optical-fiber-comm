#include "optical_source_detector.h"
#include <string.h>
#include <math.h>

/* L7: Data center link budget for 100m MMF reach */
double osd_dc_mmf_budget_dB(double P_tx_dBm, double P_rx_dBm) {
    double connectors=1.5, margin=3; return P_tx_dBm-P_rx_dBm-connectors-margin;
}

/* L7: Data center link: OM4 fiber attenuation at 850nm */
double osd_om4_attenuation_dB_per_km(void) {
    return 3.0;
}

/* L7: Data center link: OM4 modal bandwidth at 850nm */
double osd_om4_modal_bandwidth_MHz_km(void) {
    return 4700;
}

/* L7: Data center link: SMF attenuation at 1310nm */
double osd_smf1310_attenuation_dB_per_km(void) {
    return 0.35;
}

/* L8: Co-packaged optics (CPO) power efficiency target */
double osd_cpo_power_efficiency_pJ_per_bit(double total_power_W, double total_bandwidth_Tbps) {
    if(total_bandwidth_Tbps<=0)return 100;
    return total_power_W/total_bandwidth_Tbps*1e3;
}

/* L8: Silicon photonics modulator V_pi*L figure of merit */
double osd_siph_modulator_vpi_L(double Vpi_V, double L_cm) {
    return Vpi_V*L_cm;
}

/* L8: Micro-ring resonator Q factor from resonance width */
double osd_mrr_q_factor(double resonance_wl_nm, double fwhm_nm) {
    if(fwhm_nm <= 0.0) return 1.0e6;
    return resonance_wl_nm / fwhm_nm;
}

/* L9: Quantum key distribution (QKD) decoy-state protocol key rate */
double osd_qkd_decoy_key_rate(double mu, double eta, double QBER) {
    double Y0=0.5*1e-5; double Qmu=Y0+1-exp(-mu*eta);
    double Q1=mu*eta*exp(-mu)*Y0;
    return Q1*(1-2*QBER);
}

