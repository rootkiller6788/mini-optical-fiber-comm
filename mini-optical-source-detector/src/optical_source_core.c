
#include "optical_source_detector.h"
#include <string.h>
#include <math.h>
#define QE 1.602176634e-19
#define H  6.62607015e-34
#define C  2.99792458e8
#define KB 1.380649e-23

double osd_planck_einstein_energy_ev(double wl){if(wl<=0)return 0;return H*C/(QE*wl*1e-9);}
double osd_photon_energy_j(double wl){if(wl<=0)return 0;return H*C/(wl*1e-9);}

int osd_led_init(osd_led_t*led,osd_source_type_t t,double wl){
    if(!led||wl<=0)return-1;memset(led,0,sizeof(*led));
    led->type=t;led->wavelength_nm=wl;led->forward_voltage_v=1.5;
    if(wl<500)led->material=OSD_MATERIAL_INGAN;
    else if(wl<900){led->material=OSD_MATERIAL_GAAS;led->forward_voltage_v=1.8;}
    else{led->material=OSD_MATERIAL_INGAASP;led->forward_voltage_v=1.1;}
    switch(t){
    case OSD_SOURCE_LED_SLED:
        led->spectral_width_nm=(wl<900)?40:60;led->output_power_mw=0.1;
        led->modulation_bw_mhz=20;led->carrier_lifetime_ns=8;
        led->rise_time_ns=17.6;led->coupling_efficiency=0.01;
        led->temp_coeff_db_per_c=-0.02;break;
    case OSD_SOURCE_LED_ELED:
        led->spectral_width_nm=(wl<900)?30:50;led->output_power_mw=1;
        led->modulation_bw_mhz=150;led->carrier_lifetime_ns=1.1;
        led->rise_time_ns=2.42;led->coupling_efficiency=0.05;
        led->temp_coeff_db_per_c=-0.015;break;
    case OSD_SOURCE_LED_SLD:
        led->spectral_width_nm=(wl<900)?15:25;led->output_power_mw=5;
        led->modulation_bw_mhz=500;led->carrier_lifetime_ns=0.3;
        led->rise_time_ns=0.66;led->coupling_efficiency=0.10;
        led->temp_coeff_db_per_c=-0.01;break;
    default:return-1;
    }
    led->bias_current_ma=50;
    led->launched_power_dbm=10*log10(led->output_power_mw*led->coupling_efficiency);
    led->wall_plug_efficiency=(led->output_power_mw*1e-3)/(led->forward_voltage_v*led->bias_current_ma*1e-3);
    led->series_resistance_ohm=5;led->junction_capacitance_pf=50;
    return 0;
}
double osd_led_output_power(const osd_led_t*led,double ima){
    if(!led||ima<0)return 0;
    if(ima<=0.5)return 0;
    double eff=ima-0.5,plin=led->wall_plug_efficiency*led->forward_voltage_v*eff*1e3;
    double psat=led->output_power_mw*3;
    return psat>0?psat*tanh(plin/psat):plin;
}
double osd_led_modulation_bw(const osd_led_t*led){
    if(!led||led->carrier_lifetime_ns<=0)return 0;
    return 1/(2*M_PI*led->carrier_lifetime_ns*1e-9)*1e-6;
}

int osd_laser_init(osd_laser_diode_t*ld,osd_source_type_t t,double wl){
    if(!ld||wl<=0)return-1;memset(ld,0,sizeof(*ld));
    ld->type=t;ld->wavelength_nm=wl;
    if(wl<500)ld->material=OSD_MATERIAL_GAN;
    else if(wl<900)ld->material=OSD_MATERIAL_GAAS;
    else if(wl<1200)ld->material=OSD_MATERIAL_INGAAS;
    else ld->material=OSD_MATERIAL_INGAASP;
    ld->cavity_length_um=300;ld->active_width_um=2;ld->active_thickness_um=0.1;
    ld->r1=0.32;ld->r2=0.32;ld->confinement_factor=0.35;ld->internal_loss_cm=15;
    ld->gain_coefficient_cm=2000;ld->transparency_density=1.5e18;ld->gain_suppression_cm3=1e-17;
    ld->recombination_a=1e8;ld->recombination_b=1e-10;ld->recombination_c=3e-29;
    ld->carrier_lifetime_ns=2;ld->photon_lifetime_ps=2;ld->internal_quantum_eff=0.8;
    switch(t){
    case OSD_SOURCE_LD_FP:
        ld->num_longitudinal_modes=15;ld->side_mode_suppression_db=5;
        ld->linewidth_mhz=50;ld->modulation_bw_ghz=5;break;
    case OSD_SOURCE_LD_DFB:
        ld->num_longitudinal_modes=1;ld->side_mode_suppression_db=40;
        ld->linewidth_mhz=2;ld->modulation_bw_ghz=15;ld->r1=0.01;ld->r2=0.95;break;
    case OSD_SOURCE_LD_DBR:
        ld->num_longitudinal_modes=1;ld->side_mode_suppression_db=35;
        ld->linewidth_mhz=5;ld->modulation_bw_ghz=12;break;
    case OSD_SOURCE_LD_VCSEL:
        ld->cavity_length_um=1;ld->num_longitudinal_modes=1;ld->side_mode_suppression_db=30;
        ld->linewidth_mhz=50;ld->modulation_bw_ghz=25;ld->r1=0.995;ld->r2=0.998;
        ld->active_width_um=10;ld->active_thickness_um=0.03;break;
    case OSD_SOURCE_LD_ECL:
        ld->num_longitudinal_modes=1;ld->side_mode_suppression_db=50;
        ld->linewidth_mhz=0.01;ld->modulation_bw_ghz=2;ld->r1=0.001;break;
    default:
        ld->num_longitudinal_modes=10;ld->side_mode_suppression_db=10;
        ld->linewidth_mhz=30;ld->modulation_bw_ghz=8;break;
    }
    ld->rin_db_hz=-155;ld->rin_peak_freq_ghz=5;ld->spontaneous_factor=1e-4;
    ld->t0_kelvin=60;ld->temp_coefficient_nm_k=0.1;ld->thermal_resistance_k_w=80;
    ld->junction_temp_max_c=85;ld->forward_voltage_v=1.5;ld->chirp_factor=4;
    ld->threshold_current_ma=osd_laser_threshold_current(ld);
    ld->slope_efficiency_w_a=osd_laser_slope_efficiency(ld);
    ld->bias_current_ma=ld->threshold_current_ma*2;
    ld->bias_above_threshold=2;
    ld->output_power_mw=osd_laser_output_power(ld,ld->bias_current_ma);
    if(ld->forward_voltage_v>0&&ld->bias_current_ma>0)
        ld->wall_plug_efficiency=(ld->output_power_mw*1e-3)/(ld->forward_voltage_v*ld->bias_current_ma*1e-3);
    if(ld->output_power_mw>0)ld->relaxation_freq_ghz=osd_laser_relaxation_freq(ld);
    return 0;
}

double osd_laser_mirror_loss(double L_cm,double r1,double r2){
    if(L_cm<=0)return 0;
    double rp=r1*r2;
    if(rp<=0)rp=0.1024;
    return (1/(2*L_cm))*log(1/rp);
}

double osd_laser_threshold_current(const osd_laser_diode_t*ld){
    if(!ld||ld->cavity_length_um<=0)return 10;
    double Lc=ld->cavity_length_um*1e-4;
    double am=osd_laser_mirror_loss(Lc,ld->r1,ld->r2);
    double gth=(ld->internal_loss_cm+am)/ld->confinement_factor;
    if(ld->confinement_factor<=0)return 10;
    double nth=ld->transparency_density+gth/ld->gain_coefficient_cm;
    if(nth<0)nth=ld->transparency_density;
    double R=ld->recombination_a*nth+ld->recombination_b*nth*nth+ld->recombination_c*nth*nth*nth;
    double V=Lc*ld->active_width_um*1e-4*ld->active_thickness_um*1e-4;
    double ith=QE*V*R/ld->internal_quantum_eff*1000;
    if(ith<0.1)ith=0.1;if(ith>500)ith=500;
    return ith;
}

double osd_laser_slope_efficiency(const osd_laser_diode_t*ld){
    if(!ld)return 0.15;
    double Lc=ld->cavity_length_um*1e-4;
    double am=osd_laser_mirror_loss(Lc,ld->r1,ld->r2);
    double tl=ld->internal_loss_cm+am;
    if(tl<=0)return 0.15;
    double eta_d=ld->internal_quantum_eff*(am/tl);
    double eV=osd_planck_einstein_energy_ev(ld->wavelength_nm);
    return eta_d*eV;
}

double osd_laser_output_power(const osd_laser_diode_t*ld,double ima){
    if(!ld||ima<0)return 0;
    double ith=ld->threshold_current_ma;
    if(ima<=ith){
        double eV=osd_planck_einstein_energy_ev(ld->wavelength_nm);
        return ld->spontaneous_factor*ld->internal_quantum_eff*eV*(ima*1e-3)*1000;
    }
    double pout=ld->slope_efficiency_w_a*(ima-ith);
    double plim=(ld->junction_temp_max_c-25)/ld->thermal_resistance_k_w;
    if(plim<=0)plim=0.1;
    pout=plim*tanh(pout/plim);
    return pout*1000;
}

double osd_laser_linewidth(const osd_laser_diode_t*ld){
    if(!ld||ld->output_power_mw<=0)return 10;
    double nu=C/(ld->wavelength_nm*1e-9);
    double vg=C/3.5*100;
    double nsp=2;
    double Eph=H*nu;
    double Pw=ld->output_power_mw*1e-3;
    double gth=ld->threshold_gain_cm;
    if(gth<=0)gth=50;
    double Lc=ld->cavity_length_um*1e-4;
    double am=osd_laser_mirror_loss(Lc,ld->r1,ld->r2);
    double dnu=(vg*vg*Eph*gth*nsp*am)/(8*M_PI*Pw);
    dnu*=(1+ld->chirp_factor*ld->chirp_factor);
    return dnu*1e-6;
}

double osd_laser_rin(const osd_laser_diode_t*ld,double fhz){
    if(!ld)return-150;
    double fr=ld->relaxation_freq_ghz*1e9;
    if(fr<=0)fr=5e9;
    double gdamp=20e9;
    double pnorm=ld->bias_above_threshold>1?1/(ld->bias_above_threshold*ld->bias_above_threshold):1;
    double rin=1e-15*pnorm;
    double fr2=fr*fr,f2=fhz*fhz;
    double den=(fr2-f2)*(fr2-f2)+(gdamp*fhz/(2*M_PI))*(gdamp*fhz/(2*M_PI));
    if(den>0)rin*=fr2*fr2/den;
    if(rin<1e-17)rin=1e-17;
    if(rin>1e-13)rin=1e-13;
    return 10*log10(rin);
}

double osd_laser_relaxation_freq(const osd_laser_diode_t*ld){
    if(!ld)return 5;
    double vg=C/3.5*100;
    double V=ld->cavity_length_um*1e-4*ld->active_width_um*1e-4*ld->active_thickness_um*1e-4;
    if(V<=0)return 5;
    double tp=ld->photon_lifetime_ps*1e-12;
    if(tp<=0)tp=2e-12;
    double Pw=ld->output_power_mw*1e-3;
    if(Pw<=0)Pw=1e-3;
    double fr=(1/(2*M_PI))*sqrt((vg*ld->gain_coefficient_cm*Pw)/(QE*V*tp))*0.8;
    return fr*1e-9;
}

double osd_laser_modulation_response(const osd_laser_diode_t*ld,double fhz){
    if(!ld||fhz<0)return 1;
    double fr=ld->relaxation_freq_ghz*1e9;
    if(fr<=0)fr=5e9;
    double gamma=0.3e-9*fr*fr;
    if(gamma<=0)gamma=10e9;
    double fr2=fr*fr,f2=fhz*fhz;
    double num=fr2*fr2;
    double den=(fr2-f2)*(fr2-f2)+(gamma*fhz/(2*M_PI))*(gamma*fhz/(2*M_PI));
    return den>0?num/den:1;
}

double osd_laser_chirp_factor(const osd_laser_diode_t*ld,double off_nm){
    if(!ld)return 4;
    double a=(ld->type==OSD_SOURCE_LD_VCSEL)?2:(ld->type==OSD_SOURCE_LD_DFB)?3:(ld->type==OSD_SOURCE_LD_QDOT)?0.8:4;
    a*=(1+fabs(off_nm)/5);
    if(a<0.5)a=0.5;if(a>10)a=10;
    return a;
}

double osd_laser_threshold_vs_temp(const osd_laser_diode_t*ld,double Tc){
    if(!ld)return 10;
    double T0=ld->t0_kelvin;
    if(T0<=0)T0=60;
    return ld->threshold_current_ma*exp(((Tc+273.15)-(25+273.15))/T0);
}

double osd_laser_wavelength_vs_temp(const osd_laser_diode_t*ld,double Tc){
    if(!ld)return 1550;
    return ld->wavelength_nm+ld->temp_coefficient_nm_k*(Tc-25);
}
