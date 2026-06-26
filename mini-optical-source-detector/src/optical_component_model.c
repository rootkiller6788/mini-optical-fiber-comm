#include "optical_source_detector.h"
#include <string.h>
#include <math.h>

/* L3: Laser diode series resistance from contact resistivity */
double osd_laser_series_resistance_ohm(double rho_c_ohm_cm2, double contact_area_um2) {
    /* Contact resistance: R_c = rho_c / A_contact */
    /* Series resistance also includes spreading resistance from substrate */
    /* Typical rho_c = 1e-5 ohm*cm^2 for Ti/Pt/Au on p-InGaAs */
    if(contact_area_um2 <= 0.0) return 5.0;
    double area_cm2 = contact_area_um2 * 1e-8;
    return rho_c_ohm_cm2 / area_cm2;
}

/* L3: Laser diode ideality factor from I-V curve */
double osd_laser_ideality_factor(double V1, double V2, double I1, double I2, double T_K) {
    /* Diode equation: I = I0 * exp(q*V/(n*kB*T)) */
    /* Ideality factor n = q/(kB*T) * (V2-V1)/ln(I2/I1) */
    /* n=1 for diffusion-dominated, n=2 for recombination-dominated */
    double kB=8.617333262145e-5, q=1.0;
    if(I1<=0||I2<=0||T_K<=0)return 1.5;
    return q*(V2-V1)/(kB*T_K*log(I2/I1));
}

/* L4: External quantum efficiency of LED from measured power */
double osd_led_external_qe_from_power(double P_out_W, double I_A, double hnu_eV) {
    /* eta_ext = number of photons emitted / number of electrons injected */
    /* eta_ext = (P_out/hnu) / (I/q) = P_out*q/(I*hnu) */
    /* Typical values: 1-10% for SLED, 10-30% for ELED with lens */
    if(I_A<=0||hnu_eV<=0)return 0;
    return P_out_W/(I_A*hnu_eV);
}

/* L4: Einstein A coefficient (spontaneous emission rate) from dipole moment */
double osd_einstein_A_coefficient(double dipole_moment_C_m, double omega_rad_per_s, double n_refractive) {
    /* A_21 = (omega^3 * |mu|^2) / (3*pi*epsilon0*hbar*c^3) * n */
    /* This gives the spontaneous emission lifetime tau_sp = 1/A_21 */
    /* For typical semiconductor: A ~ 1e8 to 1e9 s^-1, tau_sp ~ 1-10 ns */
    double eps0=8.8541878128e-12, hbar=1.054571817e-34;
    double c=2.99792458e8;
    double omega3=omega_rad_per_s*omega_rad_per_s*omega_rad_per_s;
    double mu2=dipole_moment_C_m*dipole_moment_C_m;
    return omega3*mu2*n_refractive/(3*M_PI*eps0*hbar*c*c*c);
}

/* L4: Einstein B coefficient (stimulated emission) from A coefficient */
double osd_einstein_B_coefficient(double A_21, double hnu_J) {
    /* B_21 = (pi^2 * c^3) / (hbar * omega^3) * A_21 */
    /* Stimulated emission rate = B_21 * rho(nu) where rho is photon spectral density */
    /* B_21 = B_12 (for non-degenerate levels) */
    double hbar=1.054571817e-34, c=2.99792458e8;
    double omega=hnu_J/hbar;
    double omega3=omega*omega*omega;
    return M_PI*M_PI*c*c*c*A_21/(hbar*omega3);
}

/* L5: Optical return loss (ORL) measurement calculation */
double osd_optical_return_loss_dB(double P_incident_mW, double P_reflected_mW) {
    /* ORL = -10*log10(P_reflected/P_incident) [dB] */
    /* Higher ORL is better (less reflection) */
    /* Typical: UPC connector ORL > 55 dB, APC connector ORL > 65 dB */
    if(P_incident_mW<=0||P_reflected_mW<=0)return 99;
    double ratio=P_reflected_mW/P_incident_mW;
    if(ratio<=0)return 99;
    return -10.0*log10(ratio);
}

/* L5: Optical insertion loss from transmitted power ratio */
double osd_insertion_loss_dB(double P_in_mW, double P_out_mW) {
    /* IL = -10*log10(P_out/P_in) [dB] */
    /* For a passive component, IL > 0 (always some loss) */
    /* For an amplifier, P_out > P_in, so gain = -IL > 0 */
    if(P_in_mW<=0||P_out_mW<=0)return 99;
    double ratio=P_out_mW/P_in_mW;
    if(ratio<=0)return 99;
    return -10.0*log10(ratio);
}

/* L5: Optical polarization extinction ratio (PER) */
double osd_polarization_extinction_ratio_dB(double P_TE_mW, double P_TM_mW) {
    /* PER = 10*log10(P_TE/P_TM) for TE-dominant devices */
    /* High PER indicates good polarization selectivity */
    /* DFB lasers typically have PER > 20 dB */
    if(P_TM_mW<=0)return 40;
    double ratio=P_TE_mW/P_TM_mW;
    if(ratio<=0)return 0;
    return 10.0*log10(ratio);
}

/* L6: Optical link loss budget with statistical margin */
double osd_statistical_link_margin_dB(double P_tx_dBm, double P_rx_sens_dBm, double mean_loss_dB, double loss_stddev_dB, double sigma_coverage) {
    /* Statistical margin = P_tx - P_rx_sens - (mean_loss + sigma_coverage * loss_stddev) */
    /* For 99.9% link availability, use sigma_coverage = 3.09 */
    /* Accounts for variations in splice loss, connector repeatability, temperature */
    double worst_case_loss=mean_loss_dB+sigma_coverage*loss_stddev_dB;
    return P_tx_dBm-P_rx_sens_dBm-worst_case_loss;
}

/* L6: Optical link availability from margin statistics */
double osd_link_availability_percent(double margin_dB, double stddev_dB) {
    /* Availability = probability that received power > sensitivity */
    /* Using Gaussian model: P(P_rx > P_sens) = 0.5 * erfc(-margin/(sigma*sqrt(2))) */
    /* Typical requirement: 99.999% (five-nines) for carrier-grade systems */
    if(stddev_dB<=0)return margin_dB>0?100:0;
    double z=-margin_dB/(stddev_dB*sqrt(2.0));
    return 0.5*(1+erf(-z))*100;
}

