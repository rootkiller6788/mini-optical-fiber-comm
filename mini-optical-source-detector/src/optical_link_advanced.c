#include "optical_source_detector.h"
#include <string.h>
#include <math.h>

/* L6: Optical return loss cascaded connectors */
double osd_orl_cascaded_connectors_dB(const double *connector_ORL, int n) {
    /* Cascaded ORL: 1/ORL_total = sum(1/ORL_i) for incoherent sources */
    /* For coherent sources (laser), phase relationships matter */
    /* In practice: each connector contributes additively to reflected power */
    int i; double sum_lin=0;
    if(!connector_ORL||n<=0)return 99;
    for(i=0;i<n;i++)sum_lin+=pow(10,-connector_ORL[i]/10);
    return sum_lin>0?-10*log10(sum_lin):99;
}

/* L6: Optical crosstalk penalty in WDM systems */
double osd_wdm_crosstalk_penalty_dB(double signal_power_dBm, double crosstalk_power_dBm, double BER_target) {
    /* Crosstalk penalty: delta_P = -5*log10(1 - Q^2*Xtalk^2) */
    /* where Xtalk^2 = P_xtalk/P_signal (electrical domain) */
    /* Homodyne crosstalk (same wavelength) is much more severe than heterodyne */
    double xtalk_lin=pow(10,(crosstalk_power_dBm-signal_power_dBm)/10);
    double Q=osd_q_from_ber(BER_target);
    double penalty=1-Q*Q*xtalk_lin*xtalk_lin;
    return penalty>0?-5*log10(penalty):10;
}

/* L6: Optical SNR margin allocation in amplified links */
double osd_osnr_margin_allocation_dB(double design_osnr_dB, double required_osnr_dB, double fiber_aging_dB, double repair_margin_dB) {
    /* Total OSNR margin = design_OSNR - required_OSNR */
    /* Sub-allocated to: fiber aging (0.5-1 dB), repair (1-2 dB), */
    /* equipment aging (1 dB), measurement uncertainty (0.5 dB) */
    return design_osnr_dB-required_osnr_dB-fiber_aging_dB-repair_margin_dB;
}

/* L6: Fiber nonlinear penalty estimation (Gaussian noise model) */
double osd_gn_model_nli_dB(double P_ch_dBm, double N_ch, double L_km, double alpha_dB_km, double gamma_W_km, double BW_ch_GHz) {
    /* Gaussian Noise (GN) model for nonlinear interference (NLI) in WDM */
    /* NLI power P_NLI [dBm] ~ 3*gamma^2*P_ch^3*Leff^2*N_ch^(2) * asinh term */
    /* Used for link planning in modern coherent systems */
    double P_ch_W=pow(10,P_ch_dBm/10)*1e-3;
    double Leff=(1-exp(-alpha_dB_km/4.34*L_km))/(alpha_dB_km/4.34);
    double NLI=3*gamma_W_km*gamma_W_km*pow(P_ch_W,3)*Leff*Leff*pow(N_ch,2.0/3.0)*1e3;
    return NLI>0?10*log10(NLI):-99;
}

