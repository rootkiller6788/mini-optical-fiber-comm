#include "optical_source_detector.h"
#include <string.h>
#include <math.h>

/* L3: Fiber chromatic dispersion D from material dispersion */
double osd_fiber_dispersion_ps_nm_km(double D_mat, double D_wg) {
    return D_mat+D_wg;
}

/* L3: Pulse broadening from chromatic dispersion (Gaussian pulse) */
double osd_pulse_broadening_dispersion_ps(double T0_ps, double beta2_ps2_per_km, double L_km) {
    double T1=T0_ps*sqrt(1+(beta2_ps2_per_km*L_km/(T0_ps*T0_ps))*(beta2_ps2_per_km*L_km/(T0_ps*T0_ps)));
    return T1;
}

/* L3: Group velocity dispersion (GVD) parameter beta2 from D */
double osd_beta2_from_D_ps2_per_km(double D_ps_nm_km, double wl_nm) {
    double c=2.99792458e5; return -D_ps_nm_km*wl_nm*wl_nm/(2*M_PI*c);
}

/* L3: Dispersion length L_D = T0^2/|beta2| */
double osd_dispersion_length_km(double T0_ps, double beta2_ps2_per_km) {
    if(beta2_ps2_per_km==0)return 1e6; return T0_ps*T0_ps/fabs(beta2_ps2_per_km);
}

/* L3: Nonlinear length L_NL = 1/(gamma*P0) */
double osd_nonlinear_len_km(double gamma_per_W_km, double P0_W) {
    if(gamma_per_W_km<=0||P0_W<=0)return 1e6; return 1/(gamma_per_W_km*P0_W);
}

/* L3: Nonlinear coefficient gamma = 2*pi*n2/(lambda*Aeff) */
double osd_gamma_per_W_km(double n2_m2_per_W, double wl_nm, double Aeff_um2) {
    if(Aeff_um2<=0)return 0; return 2*M_PI*n2_m2_per_W/(wl_nm*1e-9*Aeff_um2*1e-12)*1e-3;
}

/* L3: Fiber effective area from MFD */
double osd_fiber_Aeff_um2(double MFD_um) {
    return M_PI*(MFD_um/2)*(MFD_um/2);
}

/* L3: Numerical aperture from core and cladding indices */
double osd_fiber_NA(double n_core, double n_clad) {
    double diff=n_core*n_core-n_clad*n_clad; return diff>0?sqrt(diff):0;
}

/* L3: V-number (normalized frequency) of step-index fiber */
double osd_fiber_V_number(double a_um, double NA, double wl_um) {
    return 2*M_PI*a_um*NA/wl_um;
}

/* L3: Single-mode cutoff: V < 2.405 */
int osd_fiber_is_single_mode(double V) {
    return V<2.405?1:0;
}

/* L3: Number of guided modes in step-index MMF (approximate) */
int osd_fiber_num_modes_approx(double V) {
    return (int)(V*V/2);
}

/* L4: Fiber attenuation in dB: 10*log10(P_in/P_out) */
double osd_fiber_attenuation_dB(double P_in_mW, double P_out_mW) {
    if(P_out_mW<=0)return 100; return 10*log10(P_in_mW/P_out_mW);
}

/* L4: Rayleigh scattering coefficient (1/lambda^4 dependence) */
double osd_rayleigh_scattering_dB_per_km(double wl_nm, double C_R) {
    double wl_ref=1550.0; return C_R*pow(wl_ref/wl_nm,4);
}

/* L4: Infrared absorption edge (Urbach tail) */
double osd_infrared_absorption_dB_per_km(double wl_nm) {
    double wl0=7000.0, A=5e11; return A*exp(-wl0/wl_nm);
}

/* L4: Bending loss for single-mode fiber (Marcuse formula) */
double osd_bending_loss_dB_per_turn(double R_bend_mm, double wl_nm, double MFD_um, double n_core, double n_clad) {
    if(R_bend_mm<=0)return 100; double r=R_bend_mm*1e-3;
    double k=2*M_PI/(wl_nm*1e-9); double w=MFD_um*1e-6/2;
    double gamma0=k*sqrt(n_core*n_core-n_clad*n_clad);
    return 4.34*sqrt(M_PI/(gamma0*r))*exp(-2*gamma0*gamma0*gamma0*r/(3*k*k*n_core*n_core));
}

/* L4: Macrobending loss threshold radius */
double osd_macrobending_threshold_mm(double wl_nm, double n_core, double n_clad) {
    double NA=sqrt(n_core*n_core-n_clad*n_clad);
    return wl_nm*1e-6*n_core/(NA*NA*NA)/1e-3;
}

