#include "optical_source_detector.h"
#include <string.h>
#include <math.h>

/* L7: Laser safety: IEC 60825-1 class determination from power and wavelength */
int osd_laser_safety_class(double P_out_mW, double wl_nm, int accessible) {
    if(!accessible)return 0;
    if(P_out_mW<0.00039)return 1;
    if(wl_nm>=400&&wl_nm<=700&&P_out_mW<1)return 2;
    if(P_out_mW<5)return 3; return 4;
}

/* L7: Laser safety: maximum permissible exposure (MPE) for skin (ANSI Z136.1) */
double osd_mpe_skin_W_per_cm2(double t_s, double wl_nm) {
    if(t_s<=0)return 0;
    if(wl_nm>=400&&wl_nm<=1400)return 1.1*pow(t_s,0.25)*1e-3;
    return 0.1;
}

/* L7: Laser safety: nominal ocular hazard distance (NOHD) */
double osd_nohd_m(double P_W, double divergence_rad, double MPE_W_per_cm2) {
    if(divergence_rad<=0||MPE_W_per_cm2<=0)return 0;
    double beam_area=M_PI*(divergence_rad*divergence_rad);
    double irradiance=P_W/beam_area;
    return sqrt(irradiance/(MPE_W_per_cm2*1e4))/divergence_rad;
}

/* L7: Fiber safety: hazard level based on output power (IEC 60825-2) */
int osd_fiber_safety_hazard_level(double P_out_dBm, double wl_nm) {
    if(P_out_dBm<-30)return 1;
    if(wl_nm>=400&&wl_nm<=700&&P_out_dBm<-10)return 2;
    if(P_out_dBm<0)return 3; return 4;
}

/* L7: Eye safety: retinal thermal hazard weighted radiance */
double osd_retinal_thermal_weighted_radiance(double spectral_radiance, double wl_nm) {
    double R_lambda=(wl_nm>=380&&wl_nm<=1400)?10.0*exp((wl_nm-440)/200):0;
    return spectral_radiance*R_lambda;
}

/* L7: Blue light hazard weighting function (IEC 62471) */
double osd_blue_light_hazard_weight(double wl_nm) {
    if(wl_nm<300||wl_nm>700)return 0;
    if(wl_nm<440)return 0.05*exp(-(wl_nm-440)*(wl_nm-440)/(40*40));
    return 1.0*exp(-(wl_nm-440)*(wl_nm-440)/(250*250));
}

