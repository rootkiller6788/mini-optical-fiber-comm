#include "optical_source_detector.h"
#include <string.h>
#include <math.h>

/* L3: Shot noise current RMS: sigma_s = sqrt(2q*I*BW) */
double osd_shot_noise_rms(double I_A, double BW_Hz) {
    double q=1.602176634e-19; if(I_A<0||BW_Hz<0)return 0; return sqrt(2*q*I_A*BW_Hz);
}

/* L3: Thermal noise current RMS: sigma_th = sqrt(4kT*BW/R_L) */
double osd_thermal_noise_rms(double R_L, double T_K, double BW_Hz) {
    double kB=1.380649e-23; if(R_L<=0||BW_Hz<0)return 0; return sqrt(4*kB*T_K*BW_Hz/R_L);
}

/* L3: Total receiver noise: sigma_tot = sqrt(sigma_s^2 + sigma_th^2 + sigma_dark^2) */
double osd_total_receiver_noise_rms(double I_ph, double I_dark, double R_L, double T_K, double BW_Hz) {
    double ss=osd_shot_noise_rms(I_ph,BW_Hz);
    double sd=osd_shot_noise_rms(I_dark,BW_Hz);
    double st=osd_thermal_noise_rms(R_L,T_K,BW_Hz);
    return sqrt(ss*ss+sd*sd+st*st);
}

/* L4: SNR in dB: SNR=10*log10((I_sig)^2/sigma_total^2) */
double osd_snr_db(double I_sig, double I_noise_rms) {
    if(I_noise_rms<=0||I_sig<=0)return 0; return 10*log10((I_sig*I_sig)/(I_noise_rms*I_noise_rms));
}

/* L3: Noise figure: NF = (SNR_in)/(SNR_out) = total_noise/shot_noise */
double osd_noise_figure(double I_ph, double I_dark, double R_L, double T_K, double BW_Hz) {
    double shot_var=2*1.602176634e-19*I_ph*BW_Hz;
    double tot=osd_total_receiver_noise_rms(I_ph,I_dark,R_L,T_K,BW_Hz);
    if(shot_var<=0)return 1e6; return (tot*tot)/shot_var;
}

/* L3: NEP from RMS noise and responsivity */
double osd_nep_w_per_sqrt_hz(double I_noise_rms, double R, double BW_Hz) {
    if(R<=0||BW_Hz<=0)return 1e-6; return I_noise_rms/(R*sqrt(BW_Hz));
}

/* L3: D* specific detectivity */
double osd_dstar_cm_sqrt_Hz_per_W(double A_cm2, double BW_Hz, double NEP) {
    if(NEP<=0)return 0; return sqrt(A_cm2*BW_Hz)/NEP;
}

/* L4: Shot-noise-limited SNR for ideal PIN receiver */
double osd_shot_noise_limited_snr(double P_opt_w, double R, double BW_Hz) {
    double I_ph=R*P_opt_w; if(I_ph<=0||BW_Hz<=0)return 0;
    double snr=I_ph/(2*1.602176634e-19*BW_Hz); return 10*log10(snr);
}

/* L4: Thermal-noise-limited SNR for PIN receiver */
double osd_thermal_noise_limited_snr(double P_opt_w, double R, double R_L, double T_K, double BW_Hz) {
    double I_ph=R*P_opt_w; if(I_ph<=0||R_L<=0)return 0;
    double noise2=4*1.380649e-23*T_K*BW_Hz/R_L;
    double snr=(I_ph*I_ph)/noise2; return 10*log10(snr);
}

/* L5: PIN receiver minimum detectable power for target SNR */
double osd_pin_mdp(double R, double I_dark, double R_L, double T_K, double BW_Hz, double SNR_lin) {
    double In=osd_total_receiver_noise_rms(0,I_dark,R_L,T_K,BW_Hz);
    if(R<=0)return-99; double Pmin=sqrt(SNR_lin)*In/R;
    return 10*log10(Pmin*1e3);
}

/* L5: APD receiver minimum detectable power */
double osd_apd_mdp(double R1, double M, double F, double I_dark_bulk, double I_dark_surf, double R_L, double T_K, double BW_Hz, double SNR_lin) {
    double q=1.602176634e-19,kB=1.380649e-23;
    double shot_apd=2*q*I_dark_bulk*M*M*F*BW_Hz;
    double shot_surf=2*q*I_dark_surf*BW_Hz;
    double therm=4*kB*T_K*BW_Hz/R_L;
    double In_tot=sqrt(shot_apd+shot_surf+therm);
    if(R1<=0||M<=0)return-99;
    double Pmin=sqrt(SNR_lin)*In_tot/(R1*M);
    return 10*log10(Pmin*1e3);
}

/* L5: APD optimal gain from McIntyre theory (iterative search) */
double osd_apd_opt_gain_search(double k_eff, double I_ph0, double I_noise_circuit_rms, double BW_Hz, double V_br, double V_bias_max) {
    double q=1.602176634e-19; double M,M_best=5,snr,snr_best=0;
    double dM=0.5; double M_max=osd_apd_gain_miller(V_bias_max,V_br,(k_eff>0.3?1.5:3.5));
    if(M_max>100)M_max=100; if(M_max<2)M_max=10;
    for(M=2.0;M<=M_max;M+=dM){
        double F=k_eff*M+(1-k_eff)*(2-1/M);
        double I_sig=I_ph0*M;
        double I_noise_sq=2*q*I_ph0*M*M*F*BW_Hz+I_noise_circuit_rms*I_noise_circuit_rms;
        snr=(I_sig*I_sig)/I_noise_sq;
        if(snr>snr_best){snr_best=snr;M_best=M;}
    }
    return M_best;
}

/* L6: Power penalty from extinction ratio */
double osd_power_penalty_er_db(double ER_linear) {
    if(ER_linear<=1)return 10; return 10*log10((ER_linear+1)/(ER_linear-1));
}

/* L6: Power penalty from dispersion (small penalty approximation) */
double osd_power_penalty_dispersion_db(double B_Gbps, double D_ps_nm_km, double L_km, double sigma_nm) {
    double x=2*M_PI*pow(B_Gbps*D_ps_nm_km*L_km*sigma_nm,2);
    return 5*log10(1+x);
}

/* L6: Receiver sensitivity at BER=1e-12 (Q=7.03) */
double osd_receiver_sensitivity_1e12(double R, double In_rms) {
    if(R<=0)return-99; double Q=7.03; double Pmin=Q*In_rms/R;
    return 10*log10(Pmin*1e3);
}

/* L6: BER from SNR for OOK NRZ using Gaussian approximation */
double osd_ber_from_snr_db(double SNR_dB) {
    double snr_lin=pow(10,SNR_dB/10); double Q=sqrt(snr_lin);
    return 0.5*erfc(Q/sqrt(2));
}

/* L6: Required OSNR for target BER (0.1nm reference BW) */
double osd_required_osnr_db(double BER_target, double bitrate_Gbps) {
    double Q=osd_q_from_ber(BER_target);
    double BW_signal=bitrate_Gbps*1e9; double BW_ref=12.5e9;
    double OSNR_lin=(Q*Q)*(BW_signal/BW_ref);
    return 10*log10(OSNR_lin);
}

/* L7: 10GBASE-LR OSNR requirement at BER=1e-12 */
double osd_10gbase_lr_osnr_requirement(void) {
    double Q=7.03; double BW_10G=10.3125e9; double BW_ref=12.5e9;
    double OSNR=(Q*Q)*(BW_10G/BW_ref); return 10*log10(OSNR);
}

/* L7: 100GBASE-LR4 per-lambda sensitivity at BER=1e-12 (25G NRZ) */
double osd_100gbase_lr4_sensitivity_estimate(double R, double In_rms) {
    double Q=7.03; double Pmin=Q*In_rms/R;
    return 10*log10(Pmin*1e3);
}

/* L8: Coherent QPSK theoretical sensitivity (9 photons/bit) */
double osd_coherent_qpsk_sensitivity(double bitrate_Gbps, double wl_nm) {
    double h=6.62607015e-34,c=2.99792458e8;
    double Eph=h*c/(wl_nm*1e-9); double Rb=bitrate_Gbps*1e9;
    double P_9photon=9*Eph*Rb; return 10*log10(P_9photon*1e3);
}

/* L8: Ideal homodyne BPSK sensitivity (9 photons/bit at BER=1e-9) */
double osd_homodyne_bpsk_ideal_sensitivity(double bitrate_Gbps, double wl_nm) {
    double h=6.62607015e-34,c=2.99792458e8;
    double Eph=h*c/(wl_nm*1e-9); double Rb=bitrate_Gbps*1e9;
    double N_phot=18; double P_min=N_phot*Eph*Rb;
    return 10*log10(P_min*1e3);
}

