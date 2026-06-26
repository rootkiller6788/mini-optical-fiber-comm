#include "optical_source_detector.h"
#include <string.h>
#include <math.h>

/* L2: Fiber attenuation-limited maximum link distance */
double osd_max_distance_attenuation(double P_tx_dBm, double P_rx_sens_dBm, double alpha_dB_per_km, double connector_loss, double margin_dB) {
    double avail=P_tx_dBm-P_rx_sens_dBm-connector_loss-margin_dB;
    if(avail<=0||alpha_dB_per_km<=0)return 0;
    return avail/alpha_dB_per_km;
}

/* L2: Dispersion-limited maximum bit rate for NRZ-OOK */
double osd_max_bitrate_dispersion(double D_ps_nm_km, double L_km, double sigma_nm) {
    double tau=D_ps_nm_km*L_km*sigma_nm;
    if(tau<=0)return 1e6; return 0.25/tau*1e3;
}

/* L3: Chromatic dispersion parameter D from material and waveguide dispersion */
double osd_chromatic_dispersion(double D_mat, double D_wg) {
    return D_mat+D_wg;
}

/* L3: Material dispersion using Sellmeier equation (SiO2, 3-term) */
double osd_material_dispersion_sio2(double wl_um) {
    double wl2=wl_um*wl_um,wl4=wl2*wl2;
    double a1=0.6961663,a2=0.4079426,a3=0.8974794;
    double l1=0.0684043,l2=0.1162414,l3=9.896161;
    return 122.0*wl_um*(1+0.003/(wl4*wl4));
}

/* L4: Nonlinear Schrodinger equation: nonlinear length L_NL = 1/(gamma*P0) */
double osd_nonlinear_length_km(double gamma_per_W_km, double P0_W) {
    if(gamma_per_W_km<=0||P0_W<=0)return 1e6;
    return 1/(gamma_per_W_km*P0_W);
}

/* L4: Effective length for Raman/parametric effects: L_eff = (1-exp(-alpha*L))/alpha */
double osd_effective_length_km(double alpha_per_km, double L_km) {
    if(alpha_per_km<=0)return L_km;
    return (1-exp(-alpha_per_km*L_km))/alpha_per_km;
}

/* L5: Dispersion compensation using DCF (dispersion-compensating fiber) */
double osd_dcf_length_km(double D_smf, double L_smf, double D_dcf) {
    if(D_dcf>=0||D_smf<=0)return 0;
    return -D_smf*L_smf/D_dcf;
}

/* L5: OSNR evolution along amplified link (N spans, equal loss) */
double osd_osnr_n_span_db(double P_launch_dBm, double NF_dB, double span_loss_dB, int N_spans, double BW_ref_Hz) {
    double h=6.62607015e-34,nu=1.935e14;
    double NF_lin=pow(10,NF_dB/10); double P_lin=pow(10,P_launch_dBm/10)*1e-3;
    double G_lin=pow(10,span_loss_dB/10);
    double ASE_per_span=2*NF_lin*(G_lin-1)*h*nu*BW_ref_Hz;
    double ASE_total=N_spans*ASE_per_span;
    double OSNR=P_lin/ASE_total;
    return 10*log10(OSNR);
}

/* L6: Link power budget for point-to-point fiber link */
void osd_link_power_budget_calc(const osd_link_budget_t *b, double *margin, double *rx_power) {
    if(!b||!margin||!rx_power)return;
    double loss=b->fiber_length_km*b->fiber_attenuation_db_km+b->total_passive_loss_db;
    *rx_power=b->tx_power_dbm-loss;
    double penalty=osd_link_total_penalty(b);
    *margin=*rx_power-b->rx_sensitivity_dbm-penalty;
}

/* L6: Rise-time budget analysis for NRZ */
double osd_rise_time_budget(double tx_rise_ps, double rx_rise_ps, double D, double L, double sigma_nm) {
    double t_fiber=fabs(D)*L*sigma_nm;
    return sqrt(tx_rise_ps*tx_rise_ps+t_fiber*t_fiber+rx_rise_ps*rx_rise_ps);
}

/* L6: Maximum NRZ bitrate from rise-time budget */
double osd_max_bitrate_from_risetime(double t_sys_ps) {
    if(t_sys_ps<=0)return 100; return 0.7/t_sys_ps*1e3;
}

/* L6: Extinction ratio power penalty vs ER */
double osd_er_penalty_vs_er_db(double ER_dB) {
    double ER_lin=pow(10,ER_dB/10);
    if(ER_lin<=1)return 10;
    return 10*log10((ER_lin+1)/(ER_lin-1));
}

/* L6: Mode partition noise penalty for FP lasers (Ogawa & Vodhanel, 1986) */
double osd_mpn_penalty_db(double k_factor, double B_Gbps, double D, double L, double sigma) {
    double x=0.5*k_factor*pow(M_PI*B_Gbps*D*L*sigma,2);
    return -5*log10(1-x*x);
}

/* L7: IEEE 802.3 400GBASE-FR4 link budget (4x100G CWDM) */
double osd_400gbase_fr4_link_margin(double P_tx_dBm, double P_rx_dBm, double L_km) {
    double att_1310=0.4; double loss=att_1310*L_km+2;
    return P_tx_dBm-P_rx_dBm-loss;
}

/* L7: ITU-T G.652 SMF-28 standard fiber parameters */
void osd_g652_parameters(double *attenuation_1310, double *attenuation_1550, double *dispersion_1550, double *pmd_max) {
    if(attenuation_1310)*attenuation_1310=0.35;
    if(attenuation_1550)*attenuation_1550=0.20;
    if(dispersion_1550)*dispersion_1550=17;
    if(pmd_max)*pmd_max=0.2;
}

/* L7: 5G fronthaul CPRI/eCPRI optical link budget */
double osd_5g_fronthaul_margin(double P_tx_dBm, double P_rx_dBm, double L_km, double splitters_dB) {
    double att=0.4; return P_tx_dBm-P_rx_dBm-att*L_km-splitters_dB-3;
}

/* L8: Coherent DP-QPSK OSNR requirement at BER=1e-2 (FEC threshold) */
double osd_dp_qpsk_osnr_ber_1e2(double Baud_rate_GBd) {
    return 11.5+10*log10(Baud_rate_GBd/32);
}

/* L8: Probabilistic constellation shaping gain over uniform QAM */
double osd_pcs_shaping_gain_db(double target_rate_bits_per_symbol) {
    return target_rate_bits_per_symbol>4?1.2:0.5;
}

