#include "optical_source_detector.h"
#include <string.h>
#include <math.h>

/* L6: ITU-T G.694.1 DWDM C-band channel frequency (100 GHz grid) */
double osd_dwdm_cband_freq_THz(int ch) {
    double base=191.0; return base+(ch-1)*0.1; /* ch 1=191.0 THz, ch 72=198.1 THz */
}

/* L6: DWDM channel wavelength from frequency */
double osd_dwdm_freq_to_wl_nm(double freq_THz) {
    if(freq_THz<=0)return 0; return 299792.458/freq_THz;
}

/* L6: DWDM channel count in C-band (191.0-198.1 THz, 100 GHz grid) */
int osd_dwdm_cband_max_channels(double grid_GHz) {
    double bw=7.1e12; return (int)(bw/(grid_GHz*1e9));
}

/* L6: WDM system total capacity (sum of per-channel bitrates) */
double osd_wdm_total_capacity_Tbps(double *ch_rates_Gbps, int N_ch) {
    int i; double sum=0; for(i=0;i<N_ch;i++)sum+=ch_rates_Gbps[i]; return sum*1e-3;
}

/* L6: WDM spectral efficiency (total capacity / occupied bandwidth) */
double osd_wdm_spectral_efficiency(double total_Tbps, double bw_THz) {
    if(bw_THz<=0)return 0; return total_Tbps*1e3/bw_THz;
}

/* L6: Four-wave mixing (FWM) product frequency */
double osd_fwm_product_freq_THz(double f1, double f2, double f3) {
    return f1+f2-f3;
}

/* L6: Stimulated Brillouin scattering (SBS) threshold power */
double osd_sbs_threshold_dBm(double Aeff_um2, double Leff_km, double gB) {
    double K=21; return 10*log10(K*Aeff_um2/(gB*Leff_km)*1e-3);
}

/* L6: Stimulated Raman scattering (SRS) threshold power */
double osd_srs_threshold_W(double Aeff_um2, double Leff_km, double gR) {
    double K=16; return K*Aeff_um2*1e-12/(gR*Leff_km*1e3);
}

/* L6: Self-phase modulation (SPM) nonlinear phase shift */
double osd_spm_phase_shift_rad(double gamma_per_W_km, double P_W, double Leff_km) {
    return gamma_per_W_km*P_W*Leff_km;
}

/* L6: Cross-phase modulation (XPM) phase shift from adjacent channel */
double osd_xpm_phase_shift_rad(double gamma, double P_adj_W, double Leff_km, int polarization_factor) {
    int b=(polarization_factor==0)?2:1; return b*gamma*P_adj_W*Leff_km;
}

/* L6: Nonlinear phase noise (Gordon-Mollenauer effect) variance */
double osd_gordon_mollenauer_phase_var(double gamma, double P_W, double Leff, double N_spans) {
    return 2*gamma*gamma*P_W*P_W*Leff*Leff*N_spans/3;
}

/* L7: ROADM (Reconfigurable OADM) insertion loss estimate */
double osd_roadm_loss_dB(int degree, double wss_loss_dB, double splitter_loss_dB) {
    return wss_loss_dB+splitter_loss_dB+3*log2(degree>0?degree:1);
}

/* L7: CDC-ROADM (Colorless, Directionless, Contentionless) port count */
int osd_cdc_roadm_max_ports(int add_drop_degree, int line_degree) {
    return add_drop_degree*line_degree;
}

/* L7: OpenROADM transponder line modulation format selection */
const char* osd_openroadm_modulation_format(double reach_km, double bitrate_Gbps) {
    if(reach_km<=100)return "16QAM";
    if(reach_km<=500)return "8QAM";
    if(reach_km<=1000)return"QPSK";
    return"BPSK";
}

/* L8: Probabilistic constellation shaping (PCS) entropy vs rate */
double osd_pcs_entropy_bits_per_symbol(double target_rate, double max_rate) {
    if(target_rate<=0||max_rate<=0)return 0;
    double H=target_rate/max_rate*log2(1+max_rate);
    return H>max_rate?max_rate:H;
}

/* L8: Nyquist-WDM subcarrier spacing (zero roll-off) */
double osd_nyquist_wdm_spacing_GHz(double symbol_rate_GBd, double roll_off) {
    return symbol_rate_GBd*(1+roll_off);
}

/* L8: Super-channel total bandwidth (N subcarriers at Nyquist spacing) */
double osd_superchannel_bw_GHz(int N_sc, double baud_GBd, double roll_off) {
    double spacing=osd_nyquist_wdm_spacing_GHz(baud_GBd,roll_off);
    return N_sc*spacing;
}

