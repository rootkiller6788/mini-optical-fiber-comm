#include "optical_source_detector.h"
#include <string.h>
#include <math.h>
#define QE 1.602176634e-19
#define H 6.62607015e-34
#define C 2.99792458e8
#define KB 1.380649e-23

/* L3: Steady-state carrier density from rate equation */
double osd_carrier_density_steady(const osd_laser_diode_t *ld, double I_ma) {
    double I_A,V_cm3,Ith_A,Rsp,a,b,c,N,f,df; int iter;
    if(!ld)return 0; I_A=I_ma*1e-3;
    V_cm3=ld->cavity_length_um*1e-4*ld->active_width_um*1e-4*ld->active_thickness_um*1e-4;
    if(V_cm3<=0)return ld->transparency_density;
    Ith_A=ld->threshold_current_ma*1e-3;
    if(I_A<Ith_A){
        Rsp=I_A/(QE*V_cm3); a=ld->recombination_a; b=ld->recombination_b; c=ld->recombination_c;
        N=1e17;
        for(iter=0;iter<50;iter++){
            f=a*N+b*N*N+c*N*N*N-Rsp; df=a+2*b*N+3*c*N*N;
            if(df>0)N-=f/df; if(N<0)N=1e17; if(fabs(f/Rsp)<1e-6)break;
        }
        return N;
    }
    return ld->transparency_density+ld->threshold_gain_cm/ld->gain_coefficient_cm;
}

/* L3: Steady-state photon density N_p = eta_i*tau_p*(I-I_th)/(q*V) */
double osd_photon_density_steady(const osd_laser_diode_t*ld,double I_ma){double I_A,Ith_A,V_cm3,tp_s;if(!ld)return 0;I_A=I_ma*1e-3;Ith_A=ld->threshold_current_ma*1e-3;if(I_A<=Ith_A)return 0;V_cm3=ld->cavity_length_um*1e-4*ld->active_width_um*1e-4*ld->active_thickness_um*1e-4;tp_s=ld->photon_lifetime_ps*1e-12;if(V_cm3<=0||tp_s<=0)return 0;return ld->internal_quantum_eff*tp_s*(I_A-Ith_A)/(QE*V_cm3);}

/* L3: Logarithmic gain model for QW g(N)=g0*ln(N/N_tr) */
double osd_material_gain_log(const osd_laser_diode_t*ld,double N){if(!ld||N<=0||ld->transparency_density<=0)return 0;if(N<=ld->transparency_density)return 0;return ld->gain_coefficient_cm*log(N/ld->transparency_density);}

/* L3: Linear gain model for bulk g(N)=g0*(N-N_tr) */
double osd_material_gain_linear(const osd_laser_diode_t*ld,double N){if(!ld||N<ld->transparency_density)return 0;return ld->gain_coefficient_cm*(N-ld->transparency_density);}

/* L3: Gain compression 1/(1+epsilon*Np) */
double osd_gain_saturation_factor(const osd_laser_diode_t*ld,double Np){if(!ld)return 1;return 1/(1+ld->gain_suppression_cm3*Np);}

/* L3: Differential gain dg/dN for log model = g0/N */
double osd_differential_gain(const osd_laser_diode_t*ld,double N){if(!ld||N<=0)return 0;return ld->gain_coefficient_cm/N;}

/* L4: Threshold carrier density N_th = N_tr + g_th/g0 */
double osd_threshold_carrier_density(const osd_laser_diode_t*ld){double Lc,am,gth;if(!ld)return 1e18;Lc=ld->cavity_length_um*1e-4;am=osd_laser_mirror_loss(Lc,ld->r1,ld->r2);if(ld->confinement_factor<=0||ld->gain_coefficient_cm<=0)return ld->transparency_density;gth=(ld->internal_loss_cm+am)/ld->confinement_factor;return ld->transparency_density+gth/ld->gain_coefficient_cm;}

/* L5: K-factor from damping analysis K=4*pi^2*(tau_p+epsilon/(vg*dg/dN)) */
double osd_k_factor(const osd_laser_diode_t*ld){double tau_p_s,vg_cm_s,dgdn,eps,Nth,Ks;if(!ld)return 0.3;Nth=osd_threshold_carrier_density(ld);tau_p_s=ld->photon_lifetime_ps*1e-12;vg_cm_s=C/3.5*100;dgdn=osd_differential_gain(ld,Nth);eps=ld->gain_suppression_cm3;if(vg_cm_s<=0||dgdn<=0)return 0.3;Ks=4*M_PI*M_PI*(tau_p_s+eps/(vg_cm_s*dgdn));return Ks*1e9;}

/* L5: Maximum intrinsic modulation BW f_max=2*pi*sqrt(2)/K */
double osd_max_modulation_bandwidth(const osd_laser_diode_t*ld){double K=osd_k_factor(ld)*1e-9;if(K<=0)return 30;return 2*M_PI*sqrt(2)/K*1e-9;}

/* L5: Damping rate gamma=K*f_r^2+1/tau_n */
double osd_damping_factor(const osd_laser_diode_t*ld){double Ks,fr_hz,tau_n_s,gam;if(!ld)return 20e9;Ks=osd_k_factor(ld)*1e-9;fr_hz=ld->relaxation_freq_ghz*1e9;tau_n_s=ld->carrier_lifetime_ns*1e-9;if(tau_n_s<=0)tau_n_s=2e-9;gam=Ks*fr_hz*fr_hz+1/tau_n_s;return gam;}

/* L5: Turn-on delay t_d=tau_n*ln(I/(I-I_th)) */
double osd_turn_on_delay(const osd_laser_diode_t*ld,double I_ma){double Ith,tau_n;if(!ld)return 0;Ith=ld->threshold_current_ma;tau_n=ld->carrier_lifetime_ns;if(I_ma<=Ith)return 1e6;return tau_n*log(I_ma/(I_ma-Ith));}

/* L5: Small-signal -3dB modulation bandwidth */
double osd_small_signal_bandwidth(const osd_laser_diode_t*ld){double fr,gam,fr2,g2,f3dB;if(!ld)return 5;fr=ld->relaxation_freq_ghz*1e9;gam=osd_damping_factor(ld);fr2=fr*fr;g2=(gam/(2*M_PI))*(gam/(2*M_PI));f3dB=sqrt(fr2+sqrt(2*fr2*fr2+g2*g2)-g2);return f3dB*1e-9;}

/* L6: Compute full L-I-V curve arrays */
void osd_laser_li_curve(const osd_laser_diode_t*ld,double Imax,int n,double*Io,double*Po,double*Vo){double dI;int i;if(!ld||!Io||!Po||!Vo||n<=0)return;dI=Imax/(n-1);for(i=0;i<n;i++){Io[i]=i*dI;Po[i]=osd_laser_output_power(ld,Io[i]);Vo[i]=ld->forward_voltage_v+Io[i]*1e-3*5;}}

/* L6: Temperature dependence of slope efficiency */
double osd_slope_efficiency_vs_temp(const osd_laser_diode_t*ld,double Tc){double T0;if(!ld)return 0.15;T0=ld->t0_kelvin;if(T0<=0)T0=60;return ld->slope_efficiency_w_a*exp(-(Tc-25)/T0);}

/* L6: Wall-plug efficiency as function of drive current */
double osd_wall_plug_efficiency_vs_current(const osd_laser_diode_t*ld,double Ima){double Po,Pe;if(!ld||Ima<=0)return 0;Po=osd_laser_output_power(ld,Ima)*1e-3;Pe=ld->forward_voltage_v*Ima*1e-3;return Pe>0?Po/Pe:0;}

/* L6: Find bias current maximizing wall-plug efficiency */
double osd_optimal_bias_for_wpe(const osd_laser_diode_t*ld){double Ith,I,Io,wpe,best;if(!ld)return 20;Ith=ld->threshold_current_ma;Io=Ith*2;best=0;for(I=Ith*1.1;I<=Ith*5;I+=Ith*0.1){wpe=osd_wall_plug_efficiency_vs_current(ld,I);if(wpe>best){best=wpe;Io=I;}}return Io;}
