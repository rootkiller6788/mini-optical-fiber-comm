#include "optical_source_detector.h"
#include <string.h>
#include <math.h>

/* L3: Complex refractive index and Kramers-Kronig relations */
double osd_kramers_kronig_delta_n(double alpha_cm1, double wl_um) {
    /* Kramers-Kronig: change in absorption causes change in refractive index */
    /* For semiconductor lasers, this is the physical origin of the alpha_H factor */
    /* The K-K integral relates real and imaginary parts of susceptibility */
    double k=alpha_cm1*wl_um*1e-4/(4*M_PI);
    return k*1e-3;
}

/* L3: Free-carrier plasma effect on refractive index */
double osd_plasma_index_change(double N_cm3, double wl_um, double n0) {
    /* Drude model: delta_n = -q^2*lambda^2*N/(8*pi^2*c^2*epsilon0*n0*m_eff) */
    /* Free carriers reduce refractive index (negative delta_n) */
    /* Important in silicon photonics modulators (carrier depletion/injection) */
    double q=1.602176634e-19,eps0=8.854e-12,c=2.9979e8,me=9.109e-31;
    double m_eff=0.067*me; double wl_m=wl_um*1e-6;
    return -q*q*wl_m*wl_m*N_cm3*1e6/(8*M_PI*M_PI*c*c*eps0*n0*m_eff);
}

/* L3: Franz-Keldysh effect: electroabsorption below bandgap */
double osd_franz_keldysh_absorption(double E_eV, double Eg_eV, double F_V_per_cm) {
    /* Electric field enables photon absorption below bandgap via tunneling */
    /* Used in electroabsorption modulators (EAMs) */
    /* alpha ~ exp(-4*sqrt(2*mr)*(Eg-hnu)^1.5/(3*q*hbar*F)) */
    if(F_V_per_cm<=0||E_eV>=Eg_eV)return 0;
    double hbar=6.582e-16,me=9.109e-31,mr=0.05*me;
    double arg=-4*sqrt(2*mr)*pow((Eg_eV-E_eV)*1.602e-19,1.5)/(3*1.602e-19*hbar*F_V_per_cm*1e2);
    return 1e4*exp(arg);
}

/* L3: Quantum-confined Stark effect (QCSE) in MQW modulators */
double osd_qcse_shift_eV(double F_V_per_cm, double well_width_nm) {
    /* QCSE: electric field shifts exciton absorption edge in QWs */
    /* delta_E = -q*F*L_w/2 for first-order Stark shift */
    /* Enables high-speed EA modulators with low V_pi */
    double q=1.602e-19;
    return -q*F_V_per_cm*1e2*well_width_nm*1e-9/(2*1.602e-19);
}

/* L5: EA modulator extinction ratio from absorption change */
double osd_eam_extinction_ratio_dB(double alpha_on_cm1, double alpha_off_cm1, double L_um) {
    /* ER = 10*log10(exp((alpha_on - alpha_off)*L)) = 4.343*(delta_alpha)*L */
    /* Typical EA modulator: 10 dB ER with 2V swing over 200 um length */
    /* Integrated with DFB laser = EML (Electroabsorption Modulated Laser) */
    double delta_alpha=alpha_on_cm1-alpha_off_cm1;
    return 4.343*delta_alpha*L_um*1e-4;
}

/* L5: MZI modulator V_pi from phase shifter efficiency */
double osd_mzi_vpi_V(double Vpi_L_V_cm, double phase_shifter_length_cm) {
    /* V_pi = V_pi*L / L_ps (voltage for pi phase shift) */
    /* Smaller V_pi*L figure of merit = more efficient modulator */
    /* SiPh depletion-mode: V_pi*L ~ 2 V*cm; SiPh accumulation: ~0.5 V*cm */
    if(phase_shifter_length_cm<=0)return 100;
    return Vpi_L_V_cm/phase_shifter_length_cm;
}

/* L5: MZI modulator optical bandwidth from free spectral range */
double osd_mzi_fsr_nm(double wl_nm, double n_g, double delta_L_um) {
    /* FSR = lambda^2/(n_g * delta_L) for asymmetric MZI */
    /* Used in interleavers and wavelength multiplexers */
    /* FSR determines channel spacing in MZI-based WDM filters */
    if(n_g<=0||delta_L_um<=0)return 0;
    return wl_nm*wl_nm*1e-3/(n_g*delta_L_um);
}

