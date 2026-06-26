#include "optical_source_detector.h"
#include <string.h>
#include <math.h>

/* L6: Optical supervisory channel budget in amplified systems */
double osd_osc_power_budget_dB(double P_tx_dBm, double P_rx_sens_dBm, int N_spans, double span_loss_dB) {
    /* Optical Supervisory Channel (OSC): 1510 nm or 1620 nm */
    /* Carries network management info between amplifier sites */
    /* Must survive same link attenuation as data channels */
    double total_loss=N_spans*span_loss_dB+3;
    return P_tx_dBm-P_rx_sens_dBm-total_loss;
}

/* L6: Fiber nonlinear tolerance: maximum launch power per span */
double osd_max_launch_power_dBm(double n2_m2_per_W, double Aeff_um2, double Leff_km, double nonlinear_phase_limit_rad) {
    /* Maximum launch power to limit nonlinear phase shift to < 1 rad */
    /* phi_NL = gamma * P_launch * L_eff < 1 rad for safe operation */
    /* Higher order modulation formats have stricter nonlinear tolerance */
    double gamma=2*M_PI*n2_m2_per_W/(1550e-9*Aeff_um2*1e-12)*1e-3;
    if(gamma<=0||Leff_km<=0)return 30;
    double P_max_W=nonlinear_phase_limit_rad/(gamma*Leff_km);
    return 10*log10(P_max_W*1e3);
}

/* L6: Polarization-dependent loss (PDL) system penalty */
double osd_pdl_penalty_dB(double PDL_dB, double system_margin_dB) {
    /* PDL causes signal fading for worst-case polarization alignment */
    /* PDL penalty is statistical: depends on PDL magnitude and system margin */
    /* For coherent systems: PDL < 1 dB typical, penalty < 0.5 dB */
    double penalty=PDL_dB*0.3;
    return penalty>system_margin_dB?system_margin_dB:penalty;
}

/* L6: Polarization mode dispersion (PMD) outage probability */
double osd_pmd_outage_probability(double DGD_ps, double bit_period_ps, double PMD_ps) {
    /* PMD outage: probability that instantaneous DGD > threshold */
    /* Maxwellian distribution: P(DGD > DGD_max) ~ 4.2e-5 for DGD_max = 3*mean_DGD */
    /* System design: PMD < 10% of bit period for < 10^-5 outage */
    if(PMD_ps<=0)return 0;
    double normalized=DGD_ps/(sqrt(3*M_PI/8)*PMD_ps);
    return 4.2e-5*exp(-normalized*normalized/2);
}

/* L7: IEEE 802.3bs 400GAUI-8 chip-to-module interface */
double osd_400gaui8_lane_rate_Gbps(void) {
    /* 400GAUI-8: 8 lanes of 53.125 Gbps PAM4 (26.5625 GBd) */
    /* Used for chip-to-module interface in 400GBASE-SR8/FR8/LR8 */
    /* FEC: RS(544,514) KP4 for each 50G PAM4 lane */
    return 53.125;
}

/* L7: IEEE 802.3ck 100GAUI-1 chip-to-module interface */
double osd_100gaui1_lane_rate_Gbps(void) {
    /* 100GAUI-1: single lane 106.25 Gbps PAM4 (53.125 GBd) */
    /* Enables simpler optics with fewer electrical lanes */
    /* Requires high-bandwidth electrical channel design */
    return 106.25;
}

/* L8: Hollow-core fiber (HCF) latency advantage vs SMF */
double osd_hcf_latency_us_per_km(void) {
    /* Hollow-core fiber: light travels in air core (n ~ 1.0) */
    /* vs SMF-28: n_eff ~ 1.468 */
    /* Latency reduction: ~30% (3.33 us/km vs 4.89 us/km) */
    double c=2.99792458e5; return 1e6/c;
}

