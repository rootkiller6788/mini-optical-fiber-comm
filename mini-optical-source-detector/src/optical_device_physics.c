#include "optical_source_detector.h"
#include <string.h>
#include <math.h>

/* L2: Photon statistics: probability of n photons in coherent state (Poisson) */
double osd_photon_probability_poisson(int n, double mean_photons) {
    /* Poisson: P(n) = mean^n * exp(-mean) / n! */
    if(n<0||mean_photons<0)return 0;
    double logP=n*log(mean_photons)-mean_photons;
    int k; for(k=2;k<=n;k++)logP-=log(k);
    return exp(logP);
}

/* L2: Photon statistics: mean and variance for coherent state (Poissonian) */
void osd_photon_statistics_coherent(double alpha_mag, double *mean, double *var) {
    /* Coherent state |alpha>: <n> = |alpha|^2, Var(n) = <n> */
    double nbar=alpha_mag*alpha_mag;
    if(mean)*mean=nbar; if(var)*var=nbar;
}

/* L2: Photocurrent shot noise: standard deviation vs mean current */
double osd_shot_noise_stddev(double I_mean_A, double BW_Hz, double q) {
    if(I_mean_A<0||BW_Hz<0||q<=0)return 0;
    return sqrt(2*q*I_mean_A*BW_Hz);
}

/* L3: Laser rate equation: spontaneous emission factor beta_sp effect */
double osd_beta_sp_effect_on_threshold(double beta_sp, double Ith_ideal_mA) {
    return Ith_ideal_mA*(1-beta_sp);
}

/* L3: Carrier lifetime: radiative vs non-radiative components */
double osd_carrier_lifetime_total(double tau_r_ns, double tau_nr_ns) {
    if(tau_r_ns<=0||tau_nr_ns<=0)return 0;
    return 1/(1/tau_r_ns+1/tau_nr_ns);
}

/* L3: Radiative efficiency from carrier lifetimes */
double osd_radiative_efficiency(double tau_r_ns, double tau_nr_ns) {
    double tau_tot=osd_carrier_lifetime_total(tau_r_ns,tau_nr_ns);
    if(tau_tot<=0||tau_r_ns<=0)return 0;
    return tau_tot/tau_r_ns;
}

/* L3: Auger recombination rate at carrier density N */
double osd_auger_rate(double C_coeff, double N_cm3) {
    return C_coeff*N_cm3*N_cm3*N_cm3;
}

/* L3: SRH (Shockley-Read-Hall) recombination rate */
double osd_srh_rate(double A_coeff, double N_cm3) {
    return A_coeff*N_cm3;
}

/* L3: Radiative (bimolecular) recombination rate */
double osd_radiative_rate(double B_coeff, double N_cm3) {
    return B_coeff*N_cm3*N_cm3;
}

/* L3: Total recombination rate R(N) = A*N + B*N^2 + C*N^3 */
double osd_total_recombination_rate(double A, double B, double C, double N) {
    return A*N+B*N*N+C*N*N*N;
}

/* L4: Planck blackbody spectral radiance (per unit wavelength) */
double osd_planck_spectral_radiance(double wl_m, double T_K) {
    double h=6.62607015e-34,c=2.99792458e8,kB=1.380649e-23;
    double exponent=h*c/(wl_m*kB*T_K);
    if(exponent>700)return 0;
    double B=2*h*c*c/(wl_m*wl_m*wl_m*wl_m*wl_m);
    return B/(exp(exponent)-1);
}

/* L4: Stefan-Boltzmann law: total radiated power per unit area */
double osd_stefan_boltzmann_power_W_per_m2(double T_K, double emissivity) {
    double sigma=5.670374419e-8;
    return emissivity*sigma*pow(T_K,4);
}

/* L4: Wien displacement law: peak wavelength at temperature T */
double osd_wien_peak_wavelength_nm(double T_K) {
    if(T_K<=0)return 0;
    return 2.897771955e6/T_K;
}

/* L5: Semiconductor bandgap vs temperature (Varshni formula) */
double osd_bandgap_varshni_eV(double Eg0_eV, double alpha_eV_per_K, double beta_K, double T_K) {
    return Eg0_eV-alpha_eV_per_K*T_K*T_K/(T_K+beta_K);
}

/* L5: Fermi-Dirac occupation probability */
double osd_fermi_dirac(double E_eV, double Ef_eV, double T_K) {
    double kB=8.617333262145e-5;
    double arg=(E_eV-Ef_eV)/(kB*T_K);
    if(arg>100)return 0; if(arg<-100)return 1;
    return 1/(1+exp(arg));
}

/* L5: 3D density of states in semiconductor (parabolic band) */
double osd_density_of_states_3d(double E_eV, double Ec_eV, double me_eff) {
    if(E_eV<Ec_eV)return 0;
    double h=6.62607015e-34,hbar=h/(2*M_PI);
    double m0=9.10938356e-31,eV_to_J=1.602176634e-19;
    double E_J=(E_eV-Ec_eV)*eV_to_J;
    double pre=1/(2*M_PI*M_PI)*pow(2*me_eff*m0/(hbar*hbar),1.5);
    return pre*sqrt(E_J)/1e6;
}

/* L5: Joint density of states for optical transition */
double osd_joint_density_of_states(double hnu_eV, double Eg_eV, double mr_eff) {
    if(hnu_eV<Eg_eV)return 0;
    double h=6.62607015e-34,hbar=h/(2*M_PI);
    double m0=9.10938356e-31,eV_to_J=1.602176634e-19;
    double E_J=(hnu_eV-Eg_eV)*eV_to_J;
    double pre=1/(2*M_PI*M_PI)*pow(2*mr_eff*m0/(hbar*hbar),1.5);
    return pre*sqrt(E_J)/1e6;
}

/* L5: Bernard-Duraffourg condition: quasi-Fermi level separation */
int osd_population_inversion_check(double Efc_eV, double Efv_eV, double hnu_eV) {
    return (Efc_eV-Efv_eV>hnu_eV)?1:0;
}

/* L6: Laser LI curve: hard threshold model (ideal) */
double osd_li_hard_threshold(double I_mA, double Ith_mA, double eta_W_per_A, double hnu_eV) {
    if(I_mA<=Ith_mA)return 0;
    return eta_W_per_A*(I_mA-Ith_mA)*1e-3*hnu_eV*1000;
}

/* L6: Laser LI curve: soft threshold with spontaneous emission */
double osd_li_soft_threshold(double I_mA, double Ith_mA, double eta_W_per_A, double hnu_eV, double beta) {
    double above=I_mA-Ith_mA;
    if(above<=0)return beta*I_mA*hnu_eV*1e-3*1000;
    double spont=beta*Ith_mA*hnu_eV*1e-3*1000;
    double stim=eta_W_per_A*above*hnu_eV*1000;
    return spont+stim;
}

/* L6: External differential quantum efficiency from facet powers */
double osd_external_dqe(double P_front_mW, double P_rear_mW, double I_mA, double Ith_mA, double hnu_eV) {
    double P_total_mW=P_front_mW+P_rear_mW;
    double I_above_A=(I_mA-Ith_mA)*1e-3;
    if(I_above_A<=0)return 0;
    return P_total_mW*1e-3/(I_above_A*hnu_eV);
}

