#include "optical_source_detector.h"
#include <string.h>
#include <math.h>

/* L5: Laser driver: bias-tee inductor value selection for data rate */
double osd_bias_tee_inductor_nH(double data_rate_Gbps, double laser_impedance_ohm) {
    /* Bias-tee isolates DC bias from AC modulation path */
    /* L_min = R_load / (2*pi*f_low) where f_low ~ data_rate/100 */
    /* Too small: modulation leaks into bias path, causing pattern-dependent effects */
    /* Too large: parasitic capacitance limits high-frequency performance */
    if(data_rate_Gbps<=0||laser_impedance_ohm<=0)return 100;
    double f_low=data_rate_Gbps*1e9/100;
    return laser_impedance_ohm/(2*M_PI*f_low)*1e9;
}

/* L5: Laser driver: DC blocking capacitor selection */
double osd_dc_block_capacitor_pF(double data_rate_Gbps, double input_impedance_ohm) {
    /* AC coupling capacitor: C_min = 1/(2*pi*R_in*f_low) */
    /* f_low ~ data_rate/100 for minimum pattern-dependent baseline wander */
    /* Baseline wander causes eye closure and BER degradation */
    if(data_rate_Gbps<=0||input_impedance_ohm<=0)return 1000;
    double f_low=data_rate_Gbps*1e9/100;
    return 1/(2*M_PI*input_impedance_ohm*f_low)*1e12;
}

/* L5: TIA transimpedance gain from feedback resistor */
double osd_tia_gain_dB_ohm(double Rf_ohm) {
    /* TIA gain: Z_T = V_out / I_in = R_f (for ideal op-amp) */
    /* In dB-ohm: Z_T_dB = 20*log10(R_f) */
    /* Typical values: 50 dB-ohm (316 ohm) to 80 dB-ohm (10k ohm) */
    if(Rf_ohm<=0)return 0; return 20*log10(Rf_ohm);
}

/* L5: TIA bandwidth from feedback resistor and input capacitance */
double osd_tia_bandwidth_GHz(double Rf_ohm, double Cin_pF, double GBP_GHz) {
    /* TIA -3dB bandwidth: f_3dB ~ sqrt(GBP/(2*pi*Rf*Cin)) */
    /* GBP = gain-bandwidth product of the amplifier */
    /* Trade-off: higher Rf -> lower noise but lower bandwidth */
    if(Rf_ohm<=0||Cin_pF<=0||GBP_GHz<=0)return 0;
    return sqrt(GBP_GHz*1e9/(2*M_PI*Rf_ohm*Cin_pF*1e-12))*1e-9;
}

/* L5: TIA input-referred noise current density */
double osd_tia_input_noise_density_pA_per_sqrt_Hz(double en_V_per_sqrt_Hz, double Rf_ohm, double T_K) {
    /* Input-referred noise: i_n^2 = e_n^2/Rf^2 + 4k_B*T/Rf */
    /* First term: op-amp voltage noise referred to input */
    /* Second term: feedback resistor thermal (Johnson) noise */
    double kB=1.380649e-23;
    if(Rf_ohm<=0)return 1e9;
    double vn_term=en_V_per_sqrt_Hz*en_V_per_sqrt_Hz/(Rf_ohm*Rf_ohm);
    double rf_term=4*kB*T_K/Rf_ohm;
    return sqrt(vn_term+rf_term)*1e12;
}

/* L6: Optical receiver overload limit from TIA saturation */
double osd_receiver_overload_dBm(double TIA_saturation_current_mA, double responsivity_A_per_W) {
    /* Overload: P_max = I_sat_TIA / R */
    /* TIA output saturates when input current exceeds linear range */
    /* High overload tolerance needed for PON burst-mode receivers */
    if(responsivity_A_per_W<=0)return 10;
    return 10*log10(TIA_saturation_current_mA*1e-3/responsivity_A_per_W*1e3);
}

/* L6: Burst-mode receiver settling time */
double osd_burst_mode_settling_time_ns(double TIA_BW_GHz, int bits_for_settling) {
    /* Burst-mode Rx must recover amplitude and phase in preamble */
    /* t_settle = bits_for_settling / bit_rate */
    /* Typical GPON burst preamble: 44 bits (~35 ns at 1.25 Gbps) */
    if(TIA_BW_GHz<=0)return 100;
    double bit_period=1/(TIA_BW_GHz*0.75);
    return bit_period*bits_for_settling;
}

/* L6: LA (limiting amplifier) dynamic range */
double osd_la_dynamic_range_dB(double Vin_min_mV, double Vin_max_mV) {
    /* Limiting amplifier provides constant output swing for wide input range */
    /* Dynamic range = 20*log10(Vin_max/Vin_min) */
    /* Typical: 40-50 dB for 10G LA (5 mVpp to 1 Vpp) */
    if(Vin_min_mV<=0)return 60;
    return 20*log10(Vin_max_mV/Vin_min_mV);
}

/* L5: CDR loop bandwidth for given jitter tolerance */
double osd_cdr_loop_bandwidth_MHz(double jitter_tolerance_UI, double data_rate_Gbps) {
    /* CDR loop BW determines jitter tracking vs jitter generation trade-off */
    /* Higher BW: better jitter tolerance, more jitter transfer */
    /* Lower BW: less jitter transfer, worse low-frequency jitter tolerance */
    if(data_rate_Gbps<=0)return 10;
    return data_rate_Gbps*1e3*jitter_tolerance_UI/10;
}

