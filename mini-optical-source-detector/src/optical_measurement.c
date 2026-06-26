#include "optical_source_detector.h"
#include <string.h>
#include <math.h>

/* L5: Calculate VCSEL far-field divergence angle (Gaussian beam, 1/e^2) */
double osd_vcsel_divergence_angle_deg(double w0_um, double wl_nm) {
    double theta=M_PI*w0_um*1e-6/(wl_nm*1e-9);
    if(theta<=0)return 0; return 2*atan(1/theta)*180/M_PI;
}

/* L5: Laser beam M-squared factor from measured divergence */
double osd_beam_m2_factor(double theta_measured, double theta_ideal, double w0_um, double wl_nm) {
    double theta0=M_PI*w0_um*1e-6/(wl_nm*1e-9);
    if(theta0<=0)return 1; return theta_measured/theta0;
}

/* L5: Compute coupling efficiency for Gaussian beam to single-mode fiber */
double osd_smf_coupling_efficiency_gaussian(double w_laser_um, double w_fiber_um, double offset_um) {
    double wL=w_laser_um,wF=w_fiber_um,dx=offset_um;
    double eta0=4/((wL/wF+wF/wL)*(wL/wF+wF/wL));
    double eta_offset=exp(-2*dx*dx/(wL*wL+wF*wF));
    return eta0*eta_offset;
}

/* L5: Laser threshold current extraction from L-I data (linear fit method) */
void osd_extract_threshold_from_li(const double *I_ma, const double *P_mW, int n, double *Ith, double *eta) {
    if(!I_ma||!P_mW||!Ith||!eta||n<10)return;
    int idx=0,i; double maxP=P_mW[0];
    for(i=0;i<n;i++){if(P_mW[i]>maxP){maxP=P_mW[i];idx=i;}}
    int start=idx/2;
    double Sx=0,Sy=0,Sxx=0,Sxy=0; int cnt=0;
    for(i=start;i<n;i++){Sx+=I_ma[i];Sy+=P_mW[i];Sxx+=I_ma[i]*I_ma[i];Sxy+=I_ma[i]*P_mW[i];cnt++;}
    if(cnt<3)return;
    double slope=(cnt*Sxy-Sx*Sy)/(cnt*Sxx-Sx*Sx);
    double intercept=(Sy-slope*Sx)/cnt;
    *eta=slope; *Ith=(slope>0)?-intercept/slope:0;
}

/* L5: Laser slope efficiency extraction from L-I data above threshold */
double osd_extract_slope_efficiency(const double *I_ma, const double *P_mW, int n, double Ith) {
    int i,cnt=0; double Sx=0,Sy=0,Sxx=0,Sxy=0;
    for(i=0;i<n;i++){if(I_ma[i]>Ith*1.2){Sx+=I_ma[i];Sy+=P_mW[i];Sxx+=I_ma[i]*I_ma[i];Sxy+=I_ma[i]*P_mW[i];cnt++;}}
    if(cnt<3)return 0;
    return (cnt*Sxy-Sx*Sy)/(cnt*Sxx-Sx*Sx);
}

/* L5: Optical spectrum analyzer: convert FWHM to Gaussian sigma */
double osd_fwhm_to_sigma_nm(double FWHM_nm) {
    return FWHM_nm/(2*sqrt(2*log(2)));
}

/* L5: TEC current from temperature error (linear driver model) */
double osd_tec_current_from_temp_error(double T_target_C, double T_actual_C, double Kp_A_per_C, double Ki, double *integral, double dt_s) {
    double err=T_target_C-T_actual_C;
    if(!integral)return Kp_A_per_C*err;
    *integral+=err*dt_s;
    return Kp_A_per_C*err+Ki*(*integral);
}

/* L6: Bit error rate tester: confidence interval for measured BER */
double osd_ber_confidence_upper(double measured_ber, double bits_tested, double confidence) {
    double z=1.96; /* 95% confidence */
    if(confidence>0.95)z=2.58; if(confidence<0.9)z=1.28;
    double sigma=sqrt(measured_ber*(1-measured_ber)/bits_tested);
    return measured_ber+z*sigma;
}

/* L6: Required number of bits for BER confidence */
double osd_ber_required_bits(double target_ber, double precision) {
    return 1/(target_ber*precision*precision);
}

/* L6: Optical time-domain reflectometer (OTDR): distance from round-trip time */
double osd_otdr_distance_km(double t_roundtrip_us, double n_group) {
    double c=2.99792458e5; return c*t_roundtrip_us*1e-6/(2*n_group);
}

/* L6: OTDR: fiber attenuation from trace slope (2-point method) */
double osd_otdr_attenuation_db_per_km(double P1_dB, double P2_dB, double L1_km, double L2_km) {
    double dL=L2_km-L1_km; if(dL<=0)return 0;
    return (P1_dB-P2_dB)/(2*dL);
}

/* L6: OTDR: splice loss from trace step */
double osd_otdr_splice_loss_db(double P_before_dB, double P_after_dB) {
    return (P_before_dB-P_after_dB)/2;
}

/* L6: Optical power meter: calibration factor vs wavelength */
double osd_power_meter_cal_factor(double wl_nm, double cal_wl_nm, double cal_factor) {
    double dlambda=wl_nm-cal_wl_nm;
    return cal_factor*(1+0.001*dlambda);
}

/* L6: Optical spectrum analyzer: OSNR measurement (interpolation method) */
double osd_osa_osnr_interpolation(double P_signal_dBm, double P_noise_left_dBm, double P_noise_right_dBm, double BW_signal_nm, double BW_noise_ref_nm) {
    double Pn=pow(10,(P_noise_left_dBm+P_noise_right_dBm)/20);
    double Ps=pow(10,P_signal_dBm/10); double Pn_lin=Pn*Pn;
    double OSNR=Ps/Pn_lin*(BW_signal_nm/BW_noise_ref_nm);
    return 10*log10(OSNR);
}

/* L6: Wavelength meter: convert fringe count to wavelength */
double osd_wavemeter_from_fringes(int N_fringes, double lambda_ref_nm, double L_scan_um) {
    if(N_fringes<=0||L_scan_um<=0)return 0;
    return lambda_ref_nm/(1+lambda_ref_nm*1e-9*N_fringes/(2*L_scan_um*1e-6));
}

/* L7: BERT pattern: PRBS-7 polynomial x^7+x^6+1 generator */
uint8_t osd_prbs7_next(uint8_t state) {
    uint8_t fb=((state>>6)^(state>>5))&1;
    return (uint8_t)((state<<1)|fb)&0x7F;
}

/* L7: BERT pattern: PRBS-15 polynomial x^15+x^14+1 */
uint16_t osd_prbs15_next(uint16_t state) {
    uint16_t fb=((state>>14)^(state>>13))&1;
    return (uint16_t)((state<<1)|fb);
}

/* L7: BERT pattern: PRBS-31 polynomial x^31+x^28+1 */
uint32_t osd_prbs31_next(uint32_t state) {
    uint32_t fb=((state>>30)^(state>>27))&1;
    return (state<<1)|fb;
}

/* L7: Jitter measurement: TIE from clock-data recovery phase error */
double osd_tie_jitter_ps(const double *phase_error_rad, int n, double bit_period_ps) {
    int i; double sum=0,sumsq=0;
    for(i=0;i<n;i++){double t=phase_error_rad[i]*bit_period_ps/(2*M_PI);sum+=t;sumsq+=t*t;}
    double mean=sum/n; return sqrt(sumsq/n-mean*mean);
}

/* L7: Optical eye diagram: vertical eye closure penalty */
double osd_vertical_eye_closure_penalty_db(double eye_opening_percent) {
    if(eye_opening_percent<=0||eye_opening_percent>=100)return 10;
    return -10*log10(eye_opening_percent/100);
}

