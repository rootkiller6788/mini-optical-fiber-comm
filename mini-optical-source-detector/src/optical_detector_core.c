
#include "optical_source_detector.h"
#include <string.h>
#include <math.h>
#define QE 1.602176634e-19
#define H  6.62607015e-34
#define C  2.99792458e8

double osd_responsivity(double eta,double wl){
    if(eta<=0||wl<=0)return 0;
    return eta*QE*wl*1e-9/(H*C);
}
double osd_quantum_efficiency(double R,double wl){
    if(R<=0||wl<=0)return 0;
    return R*H*C/(QE*wl*1e-9);
}
double osd_photocurrent(double R,double Pw){
    return R*Pw;
}

int osd_pin_init(osd_pin_detector_t*pin,osd_detector_type_t t,double wl){
    if(!pin||wl<=0)return-1;memset(pin,0,sizeof(*pin));
    pin->type=t;pin->load_resistance_ohm=50;pin->reverse_bias_v=5;
    if(t==OSD_DETECTOR_PIN_SI){pin->material=OSD_MATERIAL_SI;pin->wavelength_min_nm=300;pin->wavelength_max_nm=1100;}
    else if(t==OSD_DETECTOR_PIN_GE){pin->material=OSD_MATERIAL_GE;pin->wavelength_min_nm=800;pin->wavelength_max_nm=1600;}
    else{pin->material=OSD_MATERIAL_INGAAS;pin->wavelength_min_nm=1100;pin->wavelength_max_nm=1700;}
    if(wl<900){
        pin->responsivity_a_w=osd_responsivity(0.85,wl);
        pin->quantum_efficiency=0.85;pin->active_diameter_um=50;pin->depletion_width_um=10;
        pin->dark_current_na=1;pin->dark_current_bulk_na=0.5;pin->dark_current_surface_na=0.5;
        pin->junction_capacitance_pf=1;pin->bandwidth_3db_ghz=10;
    }else if(wl<1300){
        pin->responsivity_a_w=osd_responsivity(0.75,wl);
        pin->quantum_efficiency=0.75;pin->active_diameter_um=30;pin->depletion_width_um=3;
        pin->dark_current_na=10;pin->dark_current_bulk_na=5;pin->dark_current_surface_na=5;
        pin->junction_capacitance_pf=0.5;pin->bandwidth_3db_ghz=20;
    }else{
        pin->responsivity_a_w=osd_responsivity(0.90,wl);
        pin->quantum_efficiency=0.90;pin->active_diameter_um=30;pin->depletion_width_um=3;
        pin->dark_current_na=5;pin->dark_current_bulk_na=3;pin->dark_current_surface_na=2;
        pin->junction_capacitance_pf=0.3;pin->bandwidth_3db_ghz=25;
    }
    pin->series_resistance_ohm=10;pin->saturation_power_dbm=5;pin->linearity_range_db=30;
    pin->breakdown_voltage_v=(pin->material==OSD_MATERIAL_SI)?100:30;
    pin->bandwidth_rc_ghz=osd_pin_bandwidth_rc(pin->load_resistance_ohm,pin->junction_capacitance_pf);
    pin->bandwidth_transit_ghz=osd_pin_bandwidth_transit(pin->depletion_width_um,1e7);
    pin->neep_w_per_sqrt_hz=pin->dark_current_na*1e-9/pin->responsivity_a_w;
    pin->detectivity_cm_sqrt_hz_w=osd_detectivity(M_PI*(pin->active_diameter_um*1e-4/2)*(pin->active_diameter_um*1e-4/2),1,pin->neep_w_per_sqrt_hz);
    return 0;
}

double osd_pin_bandwidth_rc(double Rl,double Cj){
    if(Rl<=0||Cj<=0)return 0;
    return 1/(2*M_PI*Rl*Cj*1e-12)*1e-9;
}
double osd_pin_bandwidth_transit(double W,double vsat){
    if(W<=0||vsat<=0)return 0;
    return 0.45*vsat*100/(W*1e-4)*1e-9;
}
double osd_pin_bandwidth_total(const osd_pin_detector_t*pin){
    if(!pin)return 0;
    double frc=pin->bandwidth_rc_ghz;
    double ftt=pin->bandwidth_transit_ghz;
    if(frc<=0||ftt<=0)return frc>ftt?frc:ftt;
    return (frc*ftt)/sqrt(frc*frc+ftt*ftt);
}

int osd_apd_init(osd_apd_t*apd,osd_detector_type_t t,double wl){
    if(!apd||wl<=0)return-1;memset(apd,0,sizeof(*apd));
    apd->type=t;
    if(t==OSD_DETECTOR_APD_SI){apd->material=OSD_MATERIAL_SI;apd->wavelength_min_nm=300;apd->wavelength_max_nm=1100;apd->k_eff=0.03;apd->breakdown_voltage_v=150;}
    else if(t==OSD_DETECTOR_APD_GE){apd->material=OSD_MATERIAL_GE;apd->wavelength_min_nm=800;apd->wavelength_max_nm=1600;apd->k_eff=0.8;apd->breakdown_voltage_v=40;}
    else{apd->material=OSD_MATERIAL_INGAAS;apd->wavelength_min_nm=1100;apd->wavelength_max_nm=1700;apd->k_eff=0.5;apd->breakdown_voltage_v=60;}
    apd->responsivity_m1_a_w=osd_responsivity(0.85,wl);
    apd->quantum_efficiency=0.85;
    apd->active_diameter_um=30;apd->depletion_width_um=3;apd->multiplication_width_um=0.5;
    apd->reverse_bias_v=apd->breakdown_voltage_v*0.9;
    apd->gain_m=osd_apd_gain_miller(apd->reverse_bias_v,apd->breakdown_voltage_v,apd->k_eff>0.3?1.5:3.5);
    apd->gain_max=apd->gain_m*3;apd->gain_optimal=0;
    apd->excess_noise_factor=osd_apd_excess_noise(apd->gain_m,apd->k_eff);
    apd->dark_current_surface_na=10;apd->dark_current_bulk_na=2;
    apd->dark_current_total_na=osd_apd_dark_current(apd->dark_current_surface_na,apd->dark_current_bulk_na,apd->gain_m);
    apd->junction_capacitance_pf=0.3;apd->bandwidth_3db_ghz=15;
    apd->gain_bandwidth_product_ghz=apd->gain_m*apd->bandwidth_3db_ghz;
    apd->saturation_power_dbm=0;apd->temp_coeff_br_v_per_c=0.1;apd->temp_coeff_gain_percent=-1.5;
    apd->neep_w_per_sqrt_hz=apd->dark_current_total_na*1e-9/(apd->responsivity_m1_a_w*apd->gain_m);
    apd->gain_voltage_coeff=10;
    return 0;
}

double osd_apd_gain_miller(double Vr,double Vbr,double n){
    if(Vbr<=0||Vr>=Vbr||Vr<0)return 1;
    return 1/(1-pow(Vr/Vbr,n));
}
double osd_apd_excess_noise(double M,double keff){
    if(M<1)M=1;
    return keff*M+(1-keff)*(2-1/M);
}
double osd_apd_optimal_gain(double keff,double ith_a2hz,double iph,double BW){
    if(keff<=0||iph<=0||BW<=0)return 10;
    double k=keff;
    double Mopt=pow(ith_a2hz/(QE*iph*k*BW),1.0/(2+k));
    if(Mopt<1)Mopt=1;
    if(Mopt>100)Mopt=100;
    return Mopt;
}
double osd_apd_dark_current(double Is,double Ib,double M){
    return Is+Ib*M;
}
double osd_detector_nep(double In_rms,double R){
    if(R<=0)return 0;
    return In_rms/R;
}
double osd_detectivity(double A,double BW,double NEP){
    if(NEP<=0)return 0;
    return sqrt(A*BW)/NEP;
}
