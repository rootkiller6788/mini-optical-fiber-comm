#include "optical_source_detector.h"
#include <string.h>
#include <math.h>

/* L5: APC loop: compute monitor photodiode feedback current */
double osd_apc_feedback_current(double P_laser_mW, double tap_ratio, double R_monitor) {
    if(tap_ratio<=0||R_monitor<=0)return 0;
    return P_laser_mW*1e-3*tap_ratio*R_monitor*1e3;
}

/* L5: APC loop: error signal from target vs measured power */
double osd_apc_error_signal(double I_target_mA, double I_measured_mA) {
    return I_target_mA-I_measured_mA;
}

/* L5: APC loop: proportional-integral control update */
double osd_apc_pi_update(double error, double Kp, double Ki, double *integral, double dt) {
    if(!integral)return 0; *integral+=error*dt; return Kp*error+Ki*(*integral);
}

/* L5: Compute laser bias current for target extinction ratio */
double osd_bias_for_extinction_ratio(double I_th_mA, double I_mod_mA, double ER_linear) {
    double I_avg=I_th_mA+I_mod_mA/2;
    double I0=I_avg-I_mod_mA/2, I1=I_avg+I_mod_mA/2;
    double P0=(I0>I_th_mA)?(I0-I_th_mA):0;
    double P1=(I1>I_th_mA)?(I1-I_th_mA):0;
    if(P0<=0)return I_th_mA;
    return I_th_mA+I_mod_mA*P0/(P1+P0);
}

/* L5: Laser modulation current from OMA and slope efficiency */
double osd_modulation_current_from_oma(double OMA_mW, double eta_W_per_A) {
    if(eta_W_per_A<=0)return 0;
    return OMA_mW*1e-3/eta_W_per_A*1e3;
}

/* L6: Optical Modulation Amplitude (OMA) from average power and ER */
double osd_oma_from_avg_power(double P_avg_mW, double ER_linear) {
    return 2*P_avg_mW*(ER_linear-1)/(ER_linear+1);
}

/* L6: Average optical power from OMA and ER */
double osd_avg_power_from_oma(double OMA_mW, double ER_linear) {
    return OMA_mW*(ER_linear+1)/(2*(ER_linear-1));
}

/* L6: Optical power in dBm from mW */
double osd_dbm_from_mw(double P_mW) {
    if(P_mW<=0)return-99; return 10*log10(P_mW);
}

/* L6: Optical power in mW from dBm */
double osd_mw_from_dbm(double P_dBm) {
    return pow(10,P_dBm/10);
}

/* L6: Eye diagram Q-factor from eye opening and noise */
double osd_eye_q_factor(double eye_opening_mW, double rms_noise_uW) {
    double noise=eye_opening_mW>0?rms_noise_uW*1e-3/eye_opening_mW:0;
    return noise>0?1/noise:100;
}

/* L6: Timing jitter from phase noise (Lorentzian linewidth) */
double osd_jitter_from_linewidth(double linewidth_MHz, double bit_period_ps) {
    double sigma_tau=sqrt(linewidth_MHz*1e6*bit_period_ps*1e-12/(2*M_PI));
    return sigma_tau*1e12;
}

/* L6: BER floor from extinction ratio (ideal noise-free case) */
double osd_ber_floor_extinction(double ER_linear) {
    if(ER_linear<=1)return 0.5; return 1/(ER_linear+1);
}

/* L6: Power penalty from relative intensity noise (RIN) */
double osd_rin_power_penalty_db(double RIN_dB_per_Hz, double BW_Hz) {
    double RIN_lin=pow(10,RIN_dB_per_Hz/10);
    double penalty=1+0.5*RIN_lin*BW_Hz;
    return 10*log10(penalty);
}

/* L6: Modal noise penalty in multimode fiber (Duff et al., 1985) */
double osd_modal_noise_penalty_db(double coherence_length_um, double delta_n_fiber) {
    double N_modes=2*M_PI*M_PI*25*25*delta_n_fiber/(0.85*0.85);
    if(N_modes<=1)return 0;
    return 5*log10(N_modes);
}

/* L7: SFF-8472 DDM: convert ADC raw to temperature */
double osd_sff8472_adc_to_temperature(uint16_t adc_val) {
    return (double)adc_val/256.0*0.0625;
}

/* L7: SFF-8472 DDM: convert ADC raw to supply voltage */
double osd_sff8472_adc_to_voltage(uint16_t adc_val) {
    return (double)adc_val*0.1/256.0;
}

/* L7: SFF-8472 DDM: convert ADC raw to Tx bias current */
double osd_sff8472_adc_to_tx_bias_ma(uint16_t adc_val) {
    return (double)adc_val*0.002;
}

/* L7: SFF-8472 DDM: convert ADC raw to Tx optical power */
double osd_sff8472_adc_to_tx_power_mW(uint16_t adc_val) {
    return (double)adc_val*0.002*0.001;
}

/* L7: SFF-8472 DDM: convert ADC raw to Rx optical power */
double osd_sff8472_adc_to_rx_power_mW(uint16_t adc_val) {
    return (double)adc_val*0.002*0.001;
}

/* L7: SFF-8472 alarm flag check: temperature high warning */
int osd_sff8472_temp_high_alarm(double temp_C, double threshold_C) {
    return temp_C>threshold_C?1:0;
}

/* L7: SFF-8472 alarm: Tx bias current high/low */
int osd_sff8472_tx_bias_alarm(double I_mA, double I_low, double I_high) {
    if(I_mA<I_low||I_mA>I_high)return 1; return 0;
}

/* L7: SFF-8472 alarm: Tx power high/low */
int osd_sff8472_tx_power_alarm(double P_dBm, double P_low, double P_high) {
    if(P_dBm<P_low||P_dBm>P_high)return 1; return 0;
}

/* L7: Compute DWDM channel frequency from ITU-T G.694.1 grid */
double osd_dwdm_channel_frequency_THz(int channel_number, double grid_Hz) {
    double base=193.1; return base+(channel_number-1)*grid_Hz/1e12;
}

/* L7: Compute DWDM wavelength from ITU-T channel number */
double osd_dwdm_wavelength_nm(int channel_number, double grid_Hz) {
    double f=osd_dwdm_channel_frequency_THz(channel_number,grid_Hz)*1e12;
    return 2.99792458e8/f*1e9;
}

/* L7: Coherent receiver: carrier phase estimation using Viterbi-Viterbi algorithm */
double osd_viterbi_viterbi_phase_estimate(double I, double Q, int M_ary) {
    double phase=atan2(Q,I); double unwrapped=phase*M_ary;
    return unwrapped/M_ary;
}

/* L8: Time-domain hybrid QAM/OFDM: cyclic prefix length */
double osd_ofdm_cyclic_prefix_ns(double symbol_period_ns, double dispersion_max_ns) {
    return dispersion_max_ns;
}

/* L8: Digital subcarrier multiplexing: subcarrier spacing */
double osd_dscm_subcarrier_spacing_GHz(double Baud_rate_GBd, int num_subcarriers) {
    if(num_subcarriers<=0)return 0; return Baud_rate_GBd/num_subcarriers;
}

/* L8: Nonlinear Shannon limit for optical fiber (approximate) */
double osd_nonlinear_shannon_limit_bps_per_Hz(double SNR_dB) {
    double SNR_lin=pow(10,SNR_dB/10);
    return log2(1+SNR_lin);
}

/* L8: EDFA noise figure from population inversion */
double osd_edfa_noise_figure_dB(double n_sp) {
    return 10*log10(2*n_sp);
}

/* L8: Raman amplifier on-off gain from pump power */
double osd_raman_gain_dB(double gR, double Ppump_W, double Aeff_um2, double L_eff_km) {
    if(Aeff_um2<=0)return 0;
    double GR_dB=4.34*gR*Ppump_W*L_eff_km/Aeff_um2;
    return GR_dB;
}

