#include "optical_source_detector.h"
#include <string.h>
#include <math.h>

/* L6: Optical time-domain reflectometer spatial resolution */
double osd_otdr_spatial_resolution_m(double pulse_width_ns, double n_group) {
    /* Spatial resolution = c * pulse_width / (2 * n_group) */
    /* Determines minimum distance between two resolvable events */
    /* Typical: 1m for 10ns pulse, 0.1m for 1ns pulse */
    double c=2.99792458e8;
    if(n_group<=0)n_group=1.468;
    return c*pulse_width_ns*1e-9/(2*n_group);
}

/* L6: OTDR dynamic range from receiver sensitivity */
double osd_otdr_dynamic_range_dB(double P_peak_W, double P_noise_W, double pulse_width_ns, double avg_count) {
    /* Dynamic range = 10*log10(P_peak/P_noise) + 5*log10(avg_count) */
    /* Averaging N traces improves SNR by 5*log10(N) dB */
    /* Single-mode OTDR: 35-45 dB dynamic range typical */
    if(P_noise_W<=0)return 99;
    double base=10*log10(P_peak_W/P_noise_W);
    double avg_gain=avg_count>0?5*log10(avg_count):0;
    return base+avg_gain;
}

/* L6: Optical spectrum analyzer resolution bandwidth vs sweep time */
double osd_osa_sweep_time_s(double span_nm, double RBW_nm, double sweep_rate_nm_per_s) {
    /* Sweep time = span / sweep_rate */
    /* Resolution bandwidth (RBW) determines spectral resolution */
    /* Smaller RBW -> longer sweep time for same SNR */
    if(sweep_rate_nm_per_s<=0)return 1e6;
    return span_nm/sweep_rate_nm_per_s;
}

/* L6: Optical power budget for passive optical network (PON) */
double osd_pon_power_budget_dB(double OLT_tx_dBm, double ONU_rx_sens_dBm, double splitter_ports, double fiber_km) {
    /* PON power budget: P_tx - P_rx_min >= fiber_loss + splitter_loss + margin */
    /* Splitter loss = 10*log10(N) + excess_loss (ideal 1:N split) */
    /* GPON Class B+: 28 dB budget, Class C+: 32 dB */
    double split_loss=10*log10(splitter_ports>0?splitter_ports:1)+1.5;
    double fiber_loss=fiber_km*0.35;
    double margin=3;
    return OLT_tx_dBm-ONU_rx_sens_dBm-split_loss-fiber_loss-margin;
}

/* L7: GPON downstream wavelength (1490 nm) data rate calculation */
double osd_gpon_downstream_rate_Mbps(int FEC_enabled) {
    /* GPON downstream: 2.48832 Gbps (with FEC) or 1.24416 Gbps */
    /* Wavelength: 1490 nm (+/- 10 nm) */
    /* NRZ line coding with scrambling */
    return FEC_enabled?2488.32:1244.16;
}

/* L7: XGS-PON downstream line rate */
double osd_xgs_pon_downstream_Gbps(void) {
    /* XGS-PON (ITU-T G.9807.1): 10 Gbps symmetric */
    /* Downstream wavelength: 1577 nm (+/- 3 nm) */
    /* Upstream wavelength: 1270 nm (+/- 10 nm) */
    return 9.95328;
}

/* L7: NG-PON2 TWDM channel plan validation */
int osd_ngpon2_channel_valid(int channel_id) {
    /* NG-PON2: 4-8 wavelength channels, 100 GHz spacing */
    /* C-band (1596-1603 nm): channels 0-7 */
    /* Each channel: 10/2.5 Gbps downstream/upstream */
    return (channel_id>=0&&channel_id<=7)?1:0;
}

/* L7: 25G-PON downstream wavelength check */
int osd_25g_pon_wavelength_valid(double wl_nm) {
    /* 25G-PON (IEEE 802.3ca): 25 Gbps per wavelength */
    /* Downstream: 1358 nm (+/- 2 nm) */
    /* Upstream: 1300 nm (+/- 10 nm) */
    return (fabs(wl_nm-1358.0)<2.0)?1:0;
}

/* L8: Coherent receiver: DSP Chromatic dispersion compensation FIR length */
int osd_cdc_fir_taps(double D_ps_nm_km, double L_km, double Baud_GBd, double samples_per_symbol) {
    /* Required taps = ceil(2*pi*|beta2|*L*Baud^2 * samples_per_symbol) */
    /* For 1000km SMF link, 60 GBd: ~2000 taps typical */
    /* Frequency-domain CD compensation reduces complexity to O(N log N) */
    double c=2.99792458e5;
    double lambda=1550;
    double beta2=-D_ps_nm_km*lambda*lambda/(2*M_PI*c);
    double taps=2*M_PI*fabs(beta2)*L_km*Baud_GBd*Baud_GBd*samples_per_symbol;
    return (int)ceil(taps);
}

