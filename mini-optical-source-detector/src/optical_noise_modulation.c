
#include "optical_source_detector.h"
#include <string.h>
#include <math.h>
#define QE 1.602176634e-19
#define KB 1.380649e-23
#define H  6.62607015e-34
#define C  2.99792458e8

void osd_noise_model_init(osd_noise_model_t*n,double Pw,double R,double Id,double M,double F,double BW,double Rl,double Tk){
    if(!n)return;memset(n,0,sizeof(*n));
    n->optical_power_w=Pw;n->optical_power_dbm=10*log10(Pw*1e3);
    n->responsivity_a_w=R;n->dark_current_a=Id;
    n->multiplication_gain=M;n->excess_noise_factor=F;
    n->bandwidth_hz=BW;n->primary_photocurrent_a=R*Pw;
    n->tia_transimpedance_ohm=Rl;n->tia_input_noise_v_per_sqrt_hz=5e-9;
    n->shot_noise_a2_hz=osd_shot_noise_psd(n->primary_photocurrent_a,Id,M,F);
    n->thermal_noise_a2_hz=osd_thermal_noise_psd(Rl,Tk);
    n->dark_noise_a2_hz=2*QE*Id*M*M*F;
    n->tia_noise_a2_hz=(n->tia_input_noise_v_per_sqrt_hz*n->tia_input_noise_v_per_sqrt_hz)/(Rl*Rl)+4*KB*Tk/Rl;
    n->total_noise_a2_hz=n->shot_noise_a2_hz+n->thermal_noise_a2_hz+n->dark_noise_a2_hz+n->tia_noise_a2_hz;
    n->rms_noise_current_a=osd_total_noise_rms(n);
    n->rms_noise_power_w=n->rms_noise_current_a/R;
    n->snr_electrical_db=osd_electrical_snr(n);
    n->snr_optical_db=osd_osnr(n);
    n->neep_w_per_sqrt_hz=n->rms_noise_current_a/(R*sqrt(BW));
    n->sensitivity_dbm=osd_receiver_sensitivity(n,1e-12);
}

double osd_shot_noise_psd(double Iph,double Id,double M,double F){
    return 2*QE*(Iph+Id)*M*M*F;
}
double osd_thermal_noise_psd(double Rl,double Tk){
    if(Rl<=0)return 0;
    return 4*KB*Tk/Rl;
}
double osd_total_noise_rms(const osd_noise_model_t*n){
    if(!n)return 0;
    return sqrt(n->total_noise_a2_hz*n->bandwidth_hz);
}
double osd_electrical_snr(const osd_noise_model_t*n){
    if(!n||n->rms_noise_current_a<=0)return 0;
    double Isig=n->primary_photocurrent_a*n->multiplication_gain;
    return 10*log10((Isig*Isig)/(n->rms_noise_current_a*n->rms_noise_current_a));
}
double osd_receiver_sensitivity(const osd_noise_model_t*n,double ber){
    if(!n||n->responsivity_a_w<=0)return-40;
    double Q=osd_q_from_ber(ber);
    double Pmin=Q*n->rms_noise_current_a/(n->responsivity_a_w*n->multiplication_gain);
    return 10*log10(Pmin*1e3);
}
double osd_osnr(const osd_noise_model_t*n){
    if(!n||n->responsivity_a_w<=0)return 0;
    double Pw=n->optical_power_w;
    double Nw=n->rms_noise_power_w;
    if(Nw<=0)return 80;
    double BW_ref=12.5e9;
    double OSNR=(Pw*Pw)/(Nw*Nw)*(n->bandwidth_hz/BW_ref);
    return 10*log10(OSNR);
}

void osd_modulation_init(osd_modulation_t*m,osd_modulation_format_t fmt,double br,double ph,double pl){
    if(!m)return;memset(m,0,sizeof(*m));
    m->format=fmt;m->bitrate_gbps=br;
    m->bit_period_ps=(br>0)?1e3/br:100;
    m->power_high_mw=ph;m->power_low_mw=pl;
    m->avg_power_mw=(ph+pl)/2;
    m->extinction_ratio_db=osd_extinction_ratio_db(ph,pl);
    m->modulation_current_ma=0;
    m->bias_current_ma=0;
    m->mu1=ph;m->mu0=pl;
    m->sigma1=ph*0.05;m->sigma0=pl*0.05;
    m->q_factor=osd_q_factor(m->mu1,m->mu0,m->sigma1,m->sigma0);
    m->ber=osd_ber_from_q(m->q_factor);
    m->eye_height=osd_eye_height(m->mu1,m->mu0,m->sigma1,m->sigma0);
    m->eye_width=osd_eye_width(m->bit_period_ps,2);
    m->eye_amplitude_mw=ph-pl;
    m->rms_jitter_ps=2;m->peak_jitter_ps=14;
}

double osd_extinction_ratio_db(double ph,double pl){
    if(pl<=0||ph<=0)return 20;
    return 10*log10(ph/pl);
}
double osd_modulation_current(double ph,double pl,double eta){
    if(eta<=0)return 0;
    return (ph-pl)*1e-3/eta*1e3;
}
double osd_extinction_penalty_db(double ER_lin){
    if(ER_lin<=1)return 10;
    return 10*log10((ER_lin+1)/(ER_lin-1));
}
double osd_eye_height(double m1,double m0,double s1,double s0){
    double eye=(m1-3*s1)-(m0+3*s0);
    double amp=m1-m0;
    return amp>0?eye/amp:0;
}
double osd_eye_width(double Tb,double Jrms){
    if(Tb<=0)return 0;
    return (Tb-6*Jrms)/Tb;
}
double osd_q_factor(double m1,double m0,double s1,double s0){
    double den=s1+s0;
    return den>0?(m1-m0)/den:0;
}
double osd_ber_from_q(double Q){
    if(Q<=0)return 0.5;
    return 0.5*erfc(Q/sqrt(2));
}
double osd_q_from_ber(double ber){
    if(ber>=0.5)return 0;
    if(ber<=1e-30)return 11.5;
    if(ber<=0)return 15;
    double x=-log(ber*sqrt(2*M_PI));
    double Q=sqrt(2*x);
    return Q*(1-0.5*log(Q*Q)/(Q*Q));
}
double osd_dispersion_penalty_db(double br,double D,double L,double dl){
    double x=2*M_PI*(br*D*L*dl)*(br*D*L*dl);
    return 5*log10(1+x);
}
double osd_chirp_penalty_db(double alpha,double br,double D,double L){
    double x=2*M_PI*(br*D*L*0.1)*(br*D*L*0.1);
    return 5*log10(1+alpha*alpha*x);
}
