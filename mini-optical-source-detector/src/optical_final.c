#include "optical_source_detector.h"
#include <string.h>
#include <math.h>

/* L6: Optical time-of-flight distance measurement */
double osd_tof_distance_m(double t_roundtrip_ns, double n_index) {
    /* d = c * t / (2 * n) */
    /* Used in OTDR, LiDAR, and fiber-length measurement */
    /* Accuracy limited by timing resolution and index uncertainty */
    double c=2.99792458e8;
    if(n_index<=0)n_index=1.468;
    return c*t_roundtrip_ns*1e-9/(2*n_index);
}

/* L6: Fiber chromatic dispersion measurement (phase-shift method) */
double osd_dispersion_phase_shift_ps_nm_km(double phase1_deg, double phase2_deg, double delta_lambda_nm, double L_km, double f_mod_MHz) {
    /* D = delta_phi / (360 * f_mod * delta_lambda * L) */
    /* Phase-shift method: modulate at frequency f, measure phase vs wavelength */
    /* Standard technique for chromatic dispersion measurement (IEC 60793-1-42) */
    if(delta_lambda_nm<=0||L_km<=0||f_mod_MHz<=0)return 17;
    double dphi=phase2_deg-phase1_deg;
    return dphi/(360*f_mod_MHz*1e6*delta_lambda_nm*1e-12*L_km);
}

/* L8: Space-division multiplexing (SDM) total fiber capacity */
double osd_sdm_capacity_Tbps(double capacity_per_core_Tbps, int n_cores, int n_modes_per_core) {
    /* SDM uses multiple spatial paths: multi-core + few-mode fibers */
    /* Total capacity = N_cores * N_modes * capacity_per_spatial_channel */
    /* Record: >10 Pbps demonstrated with multi-core fiber */
    return capacity_per_core_Tbps*n_cores*n_modes_per_core;
}

/* L8: Few-mode fiber differential mode group delay compensation length */
double osd_fmf_dmgd_compensation_period_km(double DMGD_ps_per_km, double symbol_period_ps) {
    /* MIMO equalizer length N_taps ~ DMGD * L / T_symbol */
    /* For practical DSP, DMGD-limited reach ~ 1000 km with current technology */
    /* Strong mode coupling reduces required MIMO complexity */
    if(DMGD_ps_per_km<=0||symbol_period_ps<=0)return 1e6;
    return symbol_period_ps/DMGD_ps_per_km;
}

/* L9: Visible light communication (VLC) achievable data rate */
double osd_vlc_data_rate_Mbps(double LED_bw_MHz, double SNR_dB, int MIMO_streams) {
    /* Shannon capacity: C = BW * log2(1 + SNR) */
    /* VLC uses LED lighting for simultaneous illumination and communication */
    /* MIMO with LED arrays increases spatial multiplexing gain */
    double SNR_lin=pow(10,SNR_dB/10);
    double C=LED_bw_MHz*log2(1+SNR_lin)*MIMO_streams;
    return C;
}

/* L7: Fiber-to-the-home (FTTH) split ratio vs distance trade-off */
double osd_ftth_split_ratio_calc(double P_tx_dBm, double P_rx_sens_dBm, double L_km, double margin_dB) {
    /* Available split loss = P_tx - P_rx_sens - fiber_loss - margin */
    /* Split ratio N = 10^(available_loss/10) (ideal splitter) */
    /* GPON typical: 1:32 or 1:64 split */
    double fiber_loss=L_km*0.35;
    double avail=P_tx_dBm-P_rx_sens_dBm-fiber_loss-margin_dB;
    if(avail<=0)return 1;
    return pow(10,avail/10);
}

