#include "optical_source_detector.h"
#include <string.h>
#include <math.h>

/* L7: 5G fronthaul: eCPRI message types summary */
double osd_ecpri_line_rate_Gbps(double iq_sample_rate_Msps, double iq_width_bits, int num_antennas, double compression_ratio) {
    /* eCPRI supports IQ data, bit sequence, real-time control messages */
    /* Line rate = sample_rate * iq_width * 2(I+Q) * antennas * compression */
    /* Typical: 100 MHz BW * 15 bits * 2 * 4T4R = 24 Gbps */
    double rate=iq_sample_rate_Msps*iq_width_bits*2*num_antennas*compression_ratio;
    return rate*1e-3;
}

/* L7: Common public radio interface (CPRI) rate classes */
double osd_cpri_rate_class_Gbps(int option_number) {
    /* CPRI option rates: 1=614M, 2=1.22G, 3=2.45G, 4=3.07G, */
    /* 5=4.91G, 6=6.14G, 7=9.83G, 7A=8.22G, 8=10.13G, */
    /* 9=12.16G, 10=24.33G (highest defined) */
    double rates[]={0,0.6144,1.2288,2.4576,3.072,4.9152,6.144,9.8304,0};
    if(option_number==7)return 9.8304;
    if(option_number==10)return 24.33024;
    if(option_number>=1&&option_number<=7)return rates[option_number];
    return 0;
}

/* L8: Probabilistic amplitude shaping (PAS) rate adaptation */
double osd_pas_rate_adaptation(double entropy_bits_per_symbol, double code_rate) {
    /* PAS scheme: distribution matcher + FEC encoder */
    /* Net data rate = symbol_rate * (H - (1-code_rate)*log2(M)) */
    /* Allows fine-granularity rate adaptation for varying channel conditions */
    return entropy_bits_per_symbol-(1-code_rate)*log2(entropy_bits_per_symbol>0?entropy_bits_per_symbol:1);
}

/* L8: Geometric constellation shaping optimization metric */
double osd_geometric_shaping_gain_dB(double gmi_uniform, double gmi_shaped) {
    /* Geometric shaping: optimize constellation point locations */
    /* Generalized mutual information (GMI) measures achievable rate */
    /* Shaping gain = GMI_shaped - GMI_uniform [bits/symbol] */
    return gmi_shaped-gmi_uniform;
}

/* L8: Kramers-Kronig receiver for direct detection with phase retrieval */
double osd_kk_receiver_csp_adjustment(double photocurrent_mA, double min_current_mA) {
    /* KK receiver reconstructs phase from intensity for SSB signals */
    /* Requires: signal > 0 at all times (CSPR > 0 dB) */
    /* Enables field recovery with direct detection, approaching coherent performance */
    double cspr=(photocurrent_mA-min_current_mA)/min_current_mA;
    return cspr>0?10*log10(cspr):-99;
}

