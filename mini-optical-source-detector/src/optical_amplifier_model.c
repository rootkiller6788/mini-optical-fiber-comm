#include "optical_source_detector.h"
#include <string.h>
#include <math.h>

/* L5: EDFA gain from Giles model (simplified) */
double osd_edfa_gain_dB(double G_max_dB, double P_in_dBm, double P_sat_dBm) {
    return G_max_dB/(1+pow(10,(P_in_dBm-P_sat_dBm)/10));
}

/* L5: EDFA noise figure from population inversion factor n_sp */
double osd_edfa_nf_dB(double n_sp) {
    return 10*log10(2*n_sp);
}

/* L5: EDFA output power vs input power (saturation model) */
double osd_edfa_output_power_dBm(double P_in_dBm, double G_max_dB, double P_sat_out_dBm) {
    double G=osd_edfa_gain_dB(G_max_dB,P_in_dBm,P_sat_out_dBm-3);
    return P_in_dBm+G;
}

/* L5: EDFA amplified spontaneous emission (ASE) power */
double osd_edfa_ase_power_dBm(double G_lin, double NF_lin, double hnu_J, double BW_Hz) {
    return 10*log10(2*NF_lin*(G_lin-1)*hnu_J*BW_Hz*1e3);
}

/* L5: EDFA gain tilt (per nm) */
double osd_edfa_gain_tilt_dB_per_nm(double G_peak_dB, double G_edge_dB, double bw_nm) {
    if(bw_nm <= 0.0) return 0.0;
    return (G_peak_dB - G_edge_dB) / bw_nm;
}

/* L5: Raman amplifier gain coefficient */
double osd_raman_gain_coefficient_per_W_km(double gR_m_per_W, double Aeff_um2) {
    if(Aeff_um2 <= 0.0) return 0.0;
    return gR_m_per_W / (Aeff_um2 * 1e-12);
}

/* L5: SOA gain saturation model */
double osd_soa_gain_dB(double G0_dB, double P_in_dBm, double P_sat_dBm) {
    return G0_dB/(1+pow(10,(P_in_dBm-P_sat_dBm)/10));
}

/* L5: SOA noise figure (population inversion dependent) */
double osd_soa_noise_figure_dB(double n_sp, double chip_refractive_index) {
    return 10*log10(2*n_sp*chip_refractive_index/3.5);
}

/* L7: EDFA gain flattening filter (GFF) insertion loss */
double osd_edfa_gff_loss_dB(double gain_ripple_dB) {
    return gain_ripple_dB/2+1.5;
}

