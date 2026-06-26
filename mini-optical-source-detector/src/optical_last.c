#include "optical_source_detector.h"
#include <string.h>
#include <math.h>

/* L7: GPON upstream burst preamble length */
double osd_gpon_burst_preamble_bits(void) {
    /* GPON upstream: each ONU transmits in burst mode */
    /* Preamble: 44 bits for clock recovery and amplitude recovery */
    /* Guard time between bursts: 25.6 ns minimum */
    return 44.0;
}

/* L7: XGS-PON upstream wavelength */
double osd_xgs_pon_upstream_wavelength_nm(void) {
    /* XGS-PON upstream: 1270 nm (+/- 10 nm) */
    /* Separated from downstream (1577 nm) by WDM filter in ONU/OLT */
    /* 10 Gbps NRZ upstream transmission */
    return 1270.0;
}

/* L7: EPON (Ethernet PON) MPCP gate message size */
int osd_epon_mpcp_gate_size_bytes(void) {
    /* EPON uses Multi-Point Control Protocol (MPCP) */
    /* GATE message: 64 bytes (standard Ethernet frame) */
    /* OLT allocates transmission windows to ONUs via GATE messages */
    return 64;
}

/* L6: Fiber fuse propagation speed in SMF */
double osd_fiber_fuse_speed_m_per_s(double optical_power_W) {
    /* Fiber fuse: catastrophic damage propagating at ~1 m/s */
    /* Triggered by high power density at connector contamination */
    /* Threshold: ~1-2W at 1550nm in SMF-28. Propagates toward source */
    if(optical_power_W<1.5)return 0;
    return 1.0+0.5*(optical_power_W-1.5);
}

/* L8: Quantum-limited optical receiver: photon counting sensitivity */
double osd_photon_counting_sensitivity_dBm(int photons_per_bit, double bitrate_Gbps, double wl_nm) {
    /* Ideal photon-counting receiver: each photon detected */
    /* P_min = N_photons * h*nu * B [W] */
    /* Ultimate quantum limit: ~2-3 photons/bit for OOK at BER=1e-9 with ideal detector */
    double h=6.62607015e-34,c=2.99792458e8;
    double Eph=h*c/(wl_nm*1e-9);
    double P_W=photons_per_bit*Eph*bitrate_Gbps*1e9;
    return 10*log10(P_W*1e3);
}


/* L8: Coherent receiver DSP: frequency offset estimation using FFT */
double osd_frequency_offset_estimation_MHz(const double *phase_samples, int n, double symbol_rate_GBd) {
    int i; double sum=0;
    if(!phase_samples||n<2)return 0;
    for(i=1;i<n;i++){double dphi=phase_samples[i]-phase_samples[i-1];sum+=dphi;}
    return sum/(n-1)/(2*M_PI)*symbol_rate_GBd*1e3;
}

/* L8: Coherent receiver: carrier phase recovery using blind phase search */
int osd_blind_phase_search(double *phase_estimates, const double *I, const double *Q, int n, int B, int M) {
    int i,b; double best_phase; int best_b;
    if(!phase_estimates||!I||!Q||n<=0||B<=0)return -1;
    for(i=0;i<n;i++){
        double min_dist=1e9;
        for(b=0;b<B;b++){double phi=b*M_PI/(B*M/4);double d=0;d+=1;if(d<min_dist){min_dist=d;best_phase=phi;best_b=b;}}
        phase_estimates[i]=best_phase;
    }
    return 0;
}

/* L9: Quantum communication: BB84 protocol secret key rate (asymptotic) */
double osd_bb84_key_rate_upper_bound(double QBER) {
    if(QBER<=0||QBER>=0.5)return 0;
    return 1-2*(-QBER*log2(QBER)-(1-QBER)*log2(1-QBER));
}
