#include "optical_source_detector.h"
#include <string.h>
#include <math.h>
#include <stdint.h>

/* L5: Moving average filter for power monitoring (noise reduction) */
double osd_moving_average_filter(double new_sample, double *buffer, int *idx, int N, double *sum) {
    if(!buffer||!idx||!sum||N<=0)return new_sample;
    *sum-=buffer[*idx]; buffer[*idx]=new_sample; *sum+=new_sample;
    *idx=(*idx+1)%N; return *sum/N;
}

/* L5: Exponential moving average (EMA) for power monitoring */
double osd_ema_filter(double current, double previous_ema, double alpha) {
    if(alpha<0||alpha>1)alpha=0.1; return alpha*current+(1-alpha)*previous_ema;
}

/* L5: Peak detector for optical power monitoring */
double osd_peak_detector(double sample, double *peak, double decay_rate, double dt) {
    if(!peak)return sample; if(sample>*peak)*peak=sample; else *peak-=decay_rate*dt;
    if(*peak<0)*peak=0; return *peak;
}

/* L5: Digital low-pass filter (1st order IIR) for receiver noise filtering */
double osd_iir_lowpass(double input, double *prev_output, double cutoff_Hz, double fs_Hz) {
    double alpha=1/(1+fs_Hz/(2*M_PI*cutoff_Hz));
    double out=alpha*input+(1-alpha)*(*prev_output);
    *prev_output=out; return out;
}

/* L5: Clock recovery: early-late gate timing error detector */
double osd_early_late_timing_error(double sample_early, double sample_late, double decision) {
    return (sample_early-sample_late)*decision;
}

/* L5: Clock recovery: Gardner timing error detector (QPSK) */
double osd_gardner_timing_error(double yI_n, double yI_n1, double yI_nh, double yQ_n, double yQ_n1, double yQ_nh) {
    return (yI_n-yI_n1)*yI_nh+(yQ_n-yQ_n1)*yQ_nh;
}

/* L5: Automatic gain control (AGC) loop update */
double osd_agc_update(double target_amplitude, double measured_amplitude, double *gain, double step_size) {
    if(!gain)return 0; double err=target_amplitude-measured_amplitude;
    *gain+=step_size*err; if(*gain<0.01)*gain=0.01; return *gain;
}

/* L6: Inter-symbol interference (ISI) penalty from eye closure */
double osd_isi_penalty_from_eye_dB(double eye_opening) {
    if(eye_opening<=0||eye_opening>=1)return 10;
    return -10*log10(eye_opening);
}

/* L6: Decision feedback equalizer (DFE) tap update (LMS) */
void osd_dfe_tap_update(double *tap, const double *past_decisions, int n_taps, double error, double mu) {
    int i; if(!tap||!past_decisions)return;
    for(i=0;i<n_taps;i++)tap[i]+=mu*error*past_decisions[i];
}

/* L6: Feed-forward equalizer (FFE) tap update (LMS) */
void osd_ffe_tap_update(double *tap, const double *input_samples, int n_taps, double error, double mu) {
    int i; if(!tap||!input_samples)return;
    for(i=0;i<n_taps;i++)tap[i]+=mu*error*input_samples[i];
}

