/**
 * @file optical_amplifier.c
 * @brief Core implementations for optical fiber amplifiers
 *
 * This file provides the fundamental definitions and utility functions
 * for all optical amplifier types. Each function implements one
 * independent knowledge point as described in the function header.
 *
 * Knowledge coverage:
 *   L1 - Material parameter databases, gain/NF definitions
 *   L2 - Amplifier type classification and characteristics
 *   L4 - McCumber relation, Einstein coefficients, quantum NF limit
 */

#include "optical_amplifier.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

/*===========================================================================
 * L1: Amplifier Type Names
 *===========================================================================*/

const char* OAAmplifierTypeNames[OA_TYPE_COUNT] = {
    "EDFA (Erbium-Doped Fiber Amplifier)",
    "Raman Amplifier",
    "SOA (Semiconductor Optical Amplifier)",
    "PDFA (Praseodymium-Doped Fiber Amplifier)",
    "TDFA (Thulium-Doped Fiber Amplifier)",
    "BDFA (Bismuth-Doped Fiber Amplifier)",
    "Hybrid EDFA + Raman",
    "FOPA (Fiber Optical Parametric Amplifier)"
};

/*===========================================================================
 * L1: Material Parameter Initialization
 *
 * Each function populates OAMaterialParams with physically accurate
 * values from published measurements.
 *===========================================================================*/

/*
 * Standard EDFA: SiO2-GeO2 host, typical Er3+ doping.
 *
 * Reference values from:
 *   Miniscalco, JLT 1991 (cross-sections for Al/Ge silica)
 *   Desurvire, "EDFA Principles", 1994 (Er3+ spectroscopy)
 */
void oa_material_edfa_standard(OAMaterialParams* mp)
{
    if (!mp) return;
    memset(mp, 0, sizeof(OAMaterialParams));

    /* Cross-sections: peak values for 1530 nm transition */
    mp->sigma_abs_peak  = 5.5e-25;  /* m^2, 4I_15/2 -> 4I_13/2 */
    mp->sigma_ems_peak  = 5.0e-25;  /* m^2, 4I_13/2 -> 4I_15/2 */
    mp->sigma_abs_980   = 2.0e-25;  /* m^2, pump absorption at 980 nm */
    mp->sigma_abs_1480  = 0.44e-25; /* m^2, pump absorption at 1480 nm */
    mp->sigma_ems_1480  = 0.30e-25; /* m^2, pump emission at 1480 nm */
    mp->sigma_abs_pump  = 2.0e-25;  /* Default: 980 nm */
    mp->sigma_ems_signal = 5.0e-25;
    mp->sigma_abs_signal = 5.5e-25;

    /* Lifetimes */
    mp->tau_radiative     = 10.0e-3;  /* 10 ms (metastable 4I_13/2) */
    mp->tau_nonradiative  = 1.0e-9;   /* ~1 ns (4I_11/2 -> 4I_13/2) */

    /* Dopant density */
    mp->n_ion_density     = 5.0e24;   /* ~250 ppm-wt Er in silica */
    mp->ion_radius        = 0.5e-9;   /* ~0.5 nm effective Er3+ radius */

    /* Fiber geometry */
    mp->core_radius       = 2.0e-6;   /* 4 um core diameter */
    mp->core_na           = 0.22;     /* Numerical aperture */

    /* Overlap factors: Gamma = 1-exp(-2*r_core^2/w^2) */
    /* For LP01 mode in step-index fiber, typically 0.5-0.8 */
    mp->signal_overlap    = 0.65;
    mp->pump_overlap      = 0.75;

    /* Background loss (Rayleigh scattering + absorption) */
    mp->background_loss   = 0.02 / (4.343 * 1.0);  /* ~0.02 dB/m -> m^-1 */

    /* McCumber epsilon for Al/Ge silica: ~0.85 eV at 295 K */
    mp->mccumber_epsilon  = 1.36e-19;  /* 0.85 eV in Joules */

    /* Cooperative upconversion coefficient */
    /* Typically 1e-24 to 1e-22 m^3/s for Al/Ge silica EDF */
    mp->upconversion_coeff = 5.0e-24;  /* m^3/s */
}

/*
 * Al/P co-doped silica EDFA: Higher solubility for Er, less clustering.
 * Used for high-power EDFAs. Flatter gain spectrum in C-band.
 */
void oa_material_edfa_al_silica(OAMaterialParams* mp)
{
    oa_material_edfa_standard(mp);
    if (!mp) return;

    /* Al co-doping increases Er3+ solubility, allows higher doping */
    mp->n_ion_density     = 2.0e25;   /* ~1000 ppm-wt Er */
    mp->sigma_abs_peak    = 6.0e-25;
    mp->sigma_ems_peak    = 5.5e-25;
    mp->tau_radiative     = 9.0e-3;   /* slightly shorter lifetime */
    mp->core_na           = 0.25;
    mp->signal_overlap    = 0.70;
    mp->pump_overlap      = 0.78;
    mp->background_loss   = 0.03 / (4.343 * 1.0);
    mp->mccumber_epsilon  = 1.30e-19; /* ~0.81 eV */
    mp->upconversion_coeff = 2.0e-24;  /* reduced clustering */
}

/*
 * Tellurite glass EDFA: Broad gain bandwidth (C+L band).
 *
 * Reference: Mori et al., "Erbium-doped tellurite glass fibre laser
 * and amplifier", Electron. Lett., vol. 33, no. 10, pp. 863-864, 1997
 */
void oa_material_edfa_tellurite(OAMaterialParams* mp)
{
    if (!mp) return;
    memset(mp, 0, sizeof(OAMaterialParams));

    /* Tellurite has larger cross-sections and broader spectra */
    mp->sigma_abs_peak  = 7.5e-25;
    mp->sigma_ems_peak  = 7.0e-25;
    mp->sigma_abs_980   = 1.5e-25;
    mp->sigma_abs_1480  = 0.80e-25;
    mp->sigma_ems_1480  = 0.60e-25;
    mp->sigma_abs_pump  = 1.5e-25;
    mp->sigma_ems_signal = 7.0e-25;
    mp->sigma_abs_signal = 7.5e-25;

    mp->tau_radiative     = 4.0e-3;  /* 4 ms in tellurite */
    mp->tau_nonradiative  = 1.0e-9;

    mp->n_ion_density     = 3.0e25;
    mp->ion_radius        = 0.6e-9;

    mp->core_radius       = 2.0e-6;
    mp->core_na           = 0.28;    /* high index tellurite */

    mp->signal_overlap    = 0.60;
    mp->pump_overlap      = 0.70;

    mp->background_loss   = 0.05 / (4.343 * 1.0); /* higher loss */
    mp->mccumber_epsilon  = 1.12e-19; /* ~0.70 eV */
    mp->upconversion_coeff = 1.0e-23; /* higher in tellurite */
}

/*
 * SOA InGaAsP/InP material parameters.
 *
 * Reference: Connelly, "Semiconductor Optical Amplifiers", 2002
 */
void oa_material_soa_ingaasp(OAMaterialParams* mp)
{
    if (!mp) return;
    memset(mp, 0, sizeof(OAMaterialParams));

    /* SOA uses electrical pumping, not optical cross-sections
     * in the same sense. These are placeholders for compatibility. */
    mp->sigma_abs_peak  = 0.0;   /* Not applicable - electrical pumping */
    mp->sigma_ems_peak  = 0.0;
    mp->tau_radiative   = 0.3e-9;   /* ~300 ps carrier lifetime */
    mp->tau_nonradiative = 1.0e-9;

    /* Effective parameters for SOA waveguide */
    mp->core_radius     = 0.2e-6;   /* 0.4 um waveguide width */
    mp->core_na         = 0.45;
    mp->signal_overlap  = 0.35;      /* Gamma for SOA */
    mp->background_loss = 2000.0 / (4.343 * 1.0); /* ~2000 dB/m internal loss */
}

/*
 * Raman amplifier uses silica fiber nonlinear properties.
 * The Raman gain coefficient g_R is defined for the host material.
 *
 * Reference: Stolen & Ippen, "Raman gain in glass optical waveguides",
 * Appl. Phys. Lett., vol. 22, no. 6, pp. 276-278, 1973
 */
void oa_material_raman_silica(OAMaterialParams* mp)
{
    if (!mp) return;
    memset(mp, 0, sizeof(OAMaterialParams));

    /* Raman gain coefficient (m/W) - this is g_R, not a cross-section */
    mp->sigma_abs_peak  = 6.4e-14;   /* g_R peak for silica (m/W) */

    /* For Raman, "core" parameters describe the transmission fiber */
    mp->core_radius     = 4.5e-6;   /* SMF-28: ~9 um MFD */
    mp->core_na         = 0.14;
    mp->signal_overlap  = 1.0;      /* Raman is distributed in the fiber */
    mp->pump_overlap     = 1.0;
    mp->background_loss = 0.046 / (4.343 * 1000.0); /* 0.2 dB/km @1550nm -> m^-1 */
}

/*===========================================================================
 * L4: McCumber Relation
 *
 * McCumber theory (1964) relates the emission and absorption cross-sections
 * in rare-earth-doped glasses, assuming thermal equilibrium within each
 * manifold (4I_13/2 and 4I_15/2 for Er3+).
 *
 * sigma_ems(nu) = sigma_abs(nu) * exp((epsilon - h*nu) / (k_B * T))
 *
 * where epsilon is the temperature-dependent excitation energy that
 * accounts for the Stark splitting within each manifold. For Er3+ in
 * silica, epsilon ? 0.80-0.85 eV at room temperature.
 *
 * This relation allows predicting the emission spectrum from the
 * (usually easier to measure) absorption spectrum.
 *
 * Derivation:
 *   The McCumber relation follows from the Einstein relations and
 *   the assumption that the population within each Stark manifold
 *   follows a Boltzmann distribution at temperature T.
 *
 *   sigma_ems(nu) / sigma_abs(nu) = (Z_lower / Z_upper) * exp((E_zl - h*nu)/(k*T))
 *
 *   where Z_lower, Z_upper are partition functions and E_zl is the
 *   zero-line energy (energy between lowest Stark levels of each manifold).
 *
 *   With epsilon = h*nu_zl - k*T*ln(Z_upper/Z_lower), we get the
 *   simplified form above.
 *===========================================================================*/

double oa_mccumber_ems_cs(
    double sigma_abs, double wavelength, double epsilon, double T)
{
    double hc_over_lambda;

    /* Handle edge cases */
    if (T <= 0.0) T = OA_T0;
    if (sigma_abs <= 0.0) return 0.0;
    if (wavelength <= 0.0) return 0.0;

    hc_over_lambda = OA_H_PLANCK * OA_C_LIGHT / wavelength;

    return sigma_abs * exp((epsilon - hc_over_lambda) / (OA_K_BOLTZMANN * T));
}

/*===========================================================================
 * L4: Einstein A Coefficient
 *
 * For a simple two-level system, the spontaneous emission rate A_21
 * is the inverse of the radiative lifetime:
 *
 *   A_21 = 1 / tau_rad  [s^-1]
 *
 * This follows from the Einstein rate equations:
 *
 *   dN2/dt = -A_21 * N2 - B_21 * rho(nu) * N2 + B_12 * rho(nu) * N1
 *
 * In the absence of a radiation field (rho=0):
 *   N2(t) = N2(0) * exp(-t / tau_rad)
 *
 * For the full Judd-Ofelt theory applied to rare-earth ions, A is
 * calculated as a sum over electric-dipole and magnetic-dipole
 * contributions, but for practical amplifier modeling, the lifetime
 * measurement directly gives A_21.
 *===========================================================================*/

double oa_einstein_a_coeff(double tau_radiative)
{
    if (tau_radiative <= 0.0) return 0.0;
    return 1.0 / tau_radiative;
}

/*===========================================================================
 * L4: Quantum-Limited Noise Figure
 *
 * The minimum noise figure of any phase-insensitive linear amplifier
 * is NF_min = 2 (3.01 dB). This is a direct consequence of the
 * uncertainty principle: amplification necessarily adds noise.
 *
 * For an optical amplifier with population inversion:
 *
 *   NF = 2 * n_sp = 2 * N2 / (N2 - sigma_abs(Nu)/sigma_ems(Nu) * N1)
 *
 * For complete inversion (N1 = 0): n_sp = 1, NF_min = 2 (3.01 dB).
 * For 1480 nm pumping of EDFA: n_sp ? 1.4-1.6, NF ? 4.5-5 dB.
 *
 * Reference: Caves, "Quantum limits on noise in linear amplifiers",
 * Phys. Rev. D, vol. 26, no. 8, pp. 1817-1839, 1982.
 *===========================================================================*/

double oa_quantum_nf_linear(double n_sp)
{
    if (n_sp < 1.0) n_sp = 1.0;  /* Physical lower bound */
    return 2.0 * n_sp;
}

/*===========================================================================
 * L1: Conversion Functions
 *===========================================================================*/

double oa_linear_to_db(double x)
{
    if (x <= 0.0) return -200.0;  /* -200 dB is effectively zero */
    return 10.0 * log10(x);
}

double oa_db_to_linear(double db)
{
    if (db < -100.0) return 0.0;  /* Below -100 dB, effectively zero */
    return pow(10.0, db / 10.0);
}

double oa_wavelength_to_freq(double lambda)
{
    if (lambda <= 0.0) return 0.0;
    return OA_C_LIGHT / lambda;
}

double oa_freq_to_wavelength(double freq)
{
    if (freq <= 0.0) return 0.0;
    return OA_C_LIGHT / freq;
}

double oa_photon_energy(double wavelength)
{
    if (wavelength <= 0.0) return 0.0;
    return OA_H_PLANCK * OA_C_LIGHT / wavelength;
}

double oa_photon_energy_freq(double freq)
{
    return OA_H_PLANCK * freq;
}

/*===========================================================================
 * L1: Gain Definition
 *
 * G = P_out / P_in
 *
 * This is the most fundamental definition of amplifier gain.
 * In dB: G_dB = 10 * log10(G) = P_out_dBm - P_in_dBm
 *===========================================================================*/

double oa_gain_linear(double p_in_w, double p_out_w)
{
    if (p_in_w <= 0.0) return 0.0;
    return p_out_w / p_in_w;
}

/*===========================================================================
 * L2: Small-Signal Gain Approximation
 *
 * For an EDFA with complete population inversion (N2 = N_t, N1 = 0):
 *
 *   G0 = exp((sigma_ems * N_t * Gamma_s - alpha_bg) * L)
 *
 * This assumes:
 *   1. Complete inversion (N1 = 0) - valid for strong 980 nm pumping
 *   2. Homogeneous broadening
 *   3. Negligible ASE saturation
 *   4. Constant cross-sections along the fiber
 *
 * For more accurate modeling, the Giles model with spatial integration
 * is used (see edfa.c).
 *===========================================================================*/

double oa_small_signal_gain_linear_approx(
    const OAMaterialParams* mp, double length, double inversion)
{
    double g0_per_length, product;

    if (!mp || length <= 0.0) return 1.0;

    /* Gain coefficient: g = Gamma_s * (sigma_ems*N2 - sigma_abs*N1) */
    /* With inversion = N2/Nt: N2 = inversion*Nt, N1 = (1-inversion)*Nt */
    g0_per_length = mp->signal_overlap
        * (mp->sigma_ems_signal * inversion
           - mp->sigma_abs_signal * (1.0 - inversion))
        * mp->n_ion_density
        - mp->background_loss;

    /* Net gain per unit length can be negative if loss > gain */
    product = g0_per_length * length;

    /* Prevent numerical overflow */
    if (product > 50.0) product = 50.0;  /* exp(50) ? 5e21, already huge */
    if (product < -50.0) product = -50.0;

    return exp(product);
}

/*===========================================================================
 * L2: Saturation Power Calculation
 *
 * The saturation power is the output power at which the gain drops
 * to half (3 dB below) its small-signal value:
 *
 *   P_sat = h * nu * A_eff / (sigma_ems * tau * Gamma_s)
 *
 * For EDFA at 1550 nm:
 *   h*nu = 1.28e-19 J
 *   A_eff = pi * w^2 ? 5e-11 m^2 (for 4 um MFD)
 *   sigma_ems ? 5e-25 m^2
 *   tau ? 10 ms
 *   Gamma_s ? 0.65
 *   P_sat ? 1.28e-19 * 5e-11 / (5e-25 * 0.01 * 0.65) ? 2 mW = 3 dBm
 *
 * This is the saturation power for a single channel. For WDM with
 * N channels, the total saturation power scales as N * P_sat_single.
 *===========================================================================*/

double oa_saturation_power_calc(
    const OAMaterialParams* mp, double freq, double a_eff)
{
    double h_nu;

    if (!mp || freq <= 0.0 || a_eff <= 0.0) return 0.0;

    h_nu = OA_H_PLANCK * freq;

    return (h_nu * a_eff)
        / (mp->sigma_ems_signal * mp->tau_radiative * mp->signal_overlap);
}

/*===========================================================================
 * L2: Regime Determination
 *
 * Small-signal regime: P_in << P_sat ? G ? G0 (constant)
 * Saturated regime:   P_in ? P_sat ? G(P_in) = G0/(1+P_in/P_sat)
 * Deep saturation:    P_in >> P_sat ? P_out ? P_sat (clamped)
 *
 * The transition is gradual. We define:
 *   P_in < 0.1 * P_sat  ? small-signal
 *   0.1*P_sat < P_in < 10*P_sat ? saturated
 *   P_in > 10 * P_sat ? deep saturation
 *===========================================================================*/

OARegime oa_determine_regime(double p_in_w, double p_sat_w)
{
    if (p_sat_w <= 0.0) return OA_REGIME_SMALL_SIGNAL;
    if (p_in_w < 0.1 * p_sat_w) return OA_REGIME_SMALL_SIGNAL;
    if (p_in_w < 10.0 * p_sat_w) return OA_REGIME_SATURATED;
    return OA_REGIME_DEEP_SATURATION;
}

/*===========================================================================
 * L7: OSNR Computation
 *
 * OSNR = P_signal / P_ase_in_ref_bw
 *
 * For a single amplifier:
 *   P_ase = 2 * n_sp * h * nu * (G - 1) * B_ref
 *
 * So: OSNR = P_sig / [2 * n_sp * h * nu * (G - 1) * B_ref]
 *
 * For G >> 1: OSNR ? P_sig / [2 * n_sp * h * nu * G * B_ref]
 *
 * Reference bandwidth B_ref is typically 0.1 nm ? 12.5 GHz at 1550 nm,
 * corresponding to the resolution bandwidth of an optical spectrum
 * analyzer (OSA) for OSNR measurements.
 *===========================================================================*/

double oa_compute_osnr(double p_sig_w, double g_linear,
    double n_sp, double freq_hz, double ref_bw_hz)
{
    double ase_psd, ase_power_in_ref_bw;

    if (p_sig_w <= 0.0 || g_linear < 1.0) return 0.0;
    if (n_sp < 1.0) n_sp = 1.0;
    if (ref_bw_hz <= 0.0) ref_bw_hz = OA_OSNR_REF_BW_HZ;

    /* ASE PSD (both polarizations): 2 * n_sp * h * nu * (G-1) */
    ase_psd = 2.0 * n_sp * OA_H_PLANCK * freq_hz * (g_linear - 1.0);
    ase_power_in_ref_bw = ase_psd * ref_bw_hz;

    return p_sig_w / ase_power_in_ref_bw;
}

/*===========================================================================
 * L1: Power Conversion Efficiency
 *
 * PCE = (P_out - P_in) / P_pump
 *
 * Typical EDFA PCE:
 *   980 nm pumping: ~50-70% (quantum defect = 980/1550 ? 63%)
 *   1480 nm pumping: ~80-90% (quantum defect = 1480/1550 ? 95%)
 *===========================================================================*/

double oa_pce(double p_in_w, double p_out_w, double p_pump_w)
{
    if (p_pump_w <= 0.0) return 0.0;
    return (p_out_w - p_in_w) / p_pump_w;
}

/*===========================================================================
 * L2: Amplifier Type Characteristic Ranges
 *
 * These values represent typical commercial amplifier specifications.
 *===========================================================================*/

void oa_wavelength_range(OAAmplifierType type,
    double* lmin_nm, double* lmax_nm)
{
    if (!lmin_nm || !lmax_nm) return;

    switch (type) {
    case OA_TYPE_EDFA:
        *lmin_nm = 1528.0; *lmax_nm = 1610.0;  /* C+L band */
        break;
    case OA_TYPE_RAMAN:
        *lmin_nm = 1300.0; *lmax_nm = 1650.0;  /* Pump-dependent */
        break;
    case OA_TYPE_SOA:
        *lmin_nm = 1280.0; *lmax_nm = 1600.0;  /* Material-dependent */
        break;
    case OA_TYPE_PDFA:
        *lmin_nm = 1280.0; *lmax_nm = 1320.0;  /* O-band */
        break;
    case OA_TYPE_TDFA:
        *lmin_nm = 1450.0; *lmax_nm = 1520.0;  /* S-band */
        break;
    case OA_TYPE_BDFA:
        *lmin_nm = 1300.0; *lmax_nm = 1370.0;  /* O-band extended */
        break;
    case OA_TYPE_HYBRID_EDFA_RAMAN:
        *lmin_nm = 1528.0; *lmax_nm = 1625.0;  /* C+L extended */
        break;
    case OA_TYPE_PARAMETRIC:
        *lmin_nm = 1500.0; *lmax_nm = 1650.0;  /* Pump-dependent */
        break;
    default:
        *lmin_nm = 1500.0; *lmax_nm = 1600.0;
        break;
    }
}

void oa_typical_gain_range(OAAmplifierType type,
    double* gmin_db, double* gmax_db)
{
    if (!gmin_db || !gmax_db) return;

    switch (type) {
    case OA_TYPE_EDFA:      *gmin_db = 10.0; *gmax_db = 50.0; break;
    case OA_TYPE_RAMAN:     *gmin_db = 5.0;  *gmax_db = 25.0; break;
    case OA_TYPE_SOA:       *gmin_db = 10.0; *gmax_db = 30.0; break;
    case OA_TYPE_PDFA:      *gmin_db = 10.0; *gmax_db = 30.0; break;
    case OA_TYPE_TDFA:      *gmin_db = 15.0; *gmax_db = 35.0; break;
    case OA_TYPE_BDFA:      *gmin_db = 10.0; *gmax_db = 30.0; break;
    case OA_TYPE_HYBRID_EDFA_RAMAN: *gmin_db = 20.0; *gmax_db = 60.0; break;
    case OA_TYPE_PARAMETRIC: *gmin_db = 10.0; *gmax_db = 50.0; break;
    default:                 *gmin_db = 0.0;  *gmax_db = 0.0;  break;
    }
}

void oa_typical_nf_range(OAAmplifierType type,
    double* nfmin_db, double* nfmax_db)
{
    if (!nfmin_db || !nfmax_db) return;

    switch (type) {
    case OA_TYPE_EDFA:      *nfmin_db = 3.5; *nfmax_db = 7.0; break;
    case OA_TYPE_RAMAN:     *nfmin_db = -2.0; *nfmax_db = 5.0; break;
    case OA_TYPE_SOA:       *nfmin_db = 6.0; *nfmax_db = 9.0; break;
    case OA_TYPE_PDFA:      *nfmin_db = 5.0; *nfmax_db = 8.0; break;
    case OA_TYPE_TDFA:      *nfmin_db = 5.0; *nfmax_db = 7.0; break;
    case OA_TYPE_BDFA:      *nfmin_db = 5.0; *nfmax_db = 8.0; break;
    case OA_TYPE_HYBRID_EDFA_RAMAN: *nfmin_db = 0.0; *nfmax_db = 5.0; break;
    case OA_TYPE_PARAMETRIC: *nfmin_db = 3.0; *nfmax_db = 6.0; break;
    default:                 *nfmin_db = 0.0; *nfmax_db = 0.0; break;
    }
}

/*===========================================================================
 * L2: Parameter Validation
 *===========================================================================*/

int oa_validate_material_params(const OAMaterialParams* mp)
{
    if (!mp) return 0;

    /* Check for physically impossible values */
    if (mp->sigma_abs_peak < 0.0) return 0;
    if (mp->sigma_ems_peak < 0.0) return 0;
    if (mp->tau_radiative <= 0.0) return 0;
    if (mp->n_ion_density <= 0.0) return 0;
    if (mp->core_radius <= 0.0) return 0;
    if (mp->core_na <= 0.0 || mp->core_na > 2.0) return 0;
    if (mp->signal_overlap < 0.0 || mp->signal_overlap > 1.0) return 0;
    if (mp->pump_overlap < 0.0 || mp->pump_overlap > 1.0) return 0;

    return 1; /* Valid */
}

/*===========================================================================
 * L1: State Printer
 *===========================================================================*/

void oa_print_state(const OAAmplifierState* st)
{
    if (!st) return;

    printf("============================================\n");
    printf("  Optical Amplifier State Summary\n");
    printf("============================================\n");
    printf("  Type:             %s\n",
        OAAmplifierTypeNames[OA_TYPE_EDFA]); /* Default, caller should override */
    printf("  Input power:      %.2f dBm (%.3e W)\n",
        st->op.input_power_dbm, st->op.input_power_w);
    printf("  Output power:     %.2f dBm (%.3e W)\n",
        st->output_power_dbm, st->output_power_w);
    printf("  Signal wavelength: %.2f nm\n",
        st->op.signal_wavelength * 1e9);
    printf("  Pump power:       %.1f mW @ %.0f nm\n",
        st->op.pump_power_mw, st->op.pump_wavelength * 1e9);
    printf("  Residual pump:    %.2f mW\n", st->pump_residual_mw);
    printf("  Pump direction:   %s\n",
        st->op.pump_dir == OA_PUMP_FORWARD  ? "Forward" :
        st->op.pump_dir == OA_PUMP_BACKWARD ? "Backward" :
        "Bidirectional");
    printf("--------------------------------------------\n");
    printf("  Gain:             %.2f dB (linear: %.3f)\n",
        st->gain.small_signal_gain_db, st->gain.small_signal_gain_linear);
    printf("  Noise Figure:     %.2f dB (linear: %.3f)\n",
        st->noise.noise_figure_db, st->noise.noise_figure_linear);
    printf("  n_sp:             %.3f\n", st->noise.n_sp);
    printf("  OSNR (0.1nm):     %.2f dB\n", st->osnr_01nm_db);
    printf("  Avg. Inversion:   %.3f\n", st->avg_inversion);
    printf("  PCE:              %.1f %%\n", st->power_conv_efficiency * 100.0);
    printf("  Regime:           %s\n",
        st->op.regime == OA_REGIME_SMALL_SIGNAL ? "Small-signal" :
        st->op.regime == OA_REGIME_SATURATED    ? "Saturated" :
        "Deep saturation");
    printf("  Fiber length:     %.1f m\n", st->fiber_length);
    printf("  Gain tilt:        %.2f dB\n", st->gain_tilt_db);
    printf("  PDL:              %.2f dB\n", st->pdl_db);
    printf("============================================\n");
}

/*===========================================================================
 * L3: Cross-Section Spectrum Functions
 *===========================================================================*/

int oa_cs_spectrum_init(OACrossSectionSpectrum* spec,
    double lambda_min, double lambda_max, int num_points)
{
    int i;

    if (!spec || num_points < 2 || lambda_min >= lambda_max) return -1;

    spec->num_points = num_points;
    spec->lambda_min = lambda_min;
    spec->lambda_max = lambda_max;
    spec->lambda_step = (lambda_max - lambda_min) / (double)(num_points - 1);

    spec->wavelengths = (double*)malloc((size_t)num_points * sizeof(double));
    spec->sigma_abs   = (double*)malloc((size_t)num_points * sizeof(double));
    spec->sigma_ems   = (double*)malloc((size_t)num_points * sizeof(double));

    if (!spec->wavelengths || !spec->sigma_abs || !spec->sigma_ems) {
        oa_cs_spectrum_free(spec);
        return -1;
    }

    for (i = 0; i < num_points; i++) {
        spec->wavelengths[i] = lambda_min + i * spec->lambda_step;
        spec->sigma_abs[i]   = 0.0;
        spec->sigma_ems[i]   = 0.0;
    }

    return 0;
}

void oa_cs_spectrum_free(OACrossSectionSpectrum* spec)
{
    if (!spec) return;
    free(spec->wavelengths);
    free(spec->sigma_abs);
    free(spec->sigma_ems);
    spec->wavelengths = NULL;
    spec->sigma_abs   = NULL;
    spec->sigma_ems   = NULL;
    spec->num_points  = 0;
}

/*===========================================================================
 * L3: Lorentzian Lineshape Filling
 *
 * The lineshape function for a homogeneously broadened transition is:
 *
 *   g(nu) = (Delta_nu / (2 * pi)) / ((nu - nu_0)^2 + (Delta_nu / 2)^2)
 *
 * where Delta_nu is the FWHM in frequency. The cross-section is:
 *
 *   sigma(nu) = sigma_peak * g(nu) / g(nu_0)
 *             = sigma_peak * (Delta_nu/2)^2 / ((nu-nu_0)^2 + (Delta_nu/2)^2)
 *
 * In wavelength domain (approximate for narrow bandwidths):
 *
 *   sigma(lambda) = sigma_peak * (Delta_lambda)^2
 *                 / (4 * (lambda - lambda_0)^2 + (Delta_lambda)^2)
 *===========================================================================*/

int oa_cs_fill_lorentzian(OACrossSectionSpectrum* spec,
    double lambda_peak, double sigma_peak,
    double fwhm_nm, int is_emission)
{
    int i;
    double lambda, delta, half_fwhm_sq;
    double* target_array;

    if (!spec || spec->num_points <= 0 || fwhm_nm <= 0.0) return -1;

    target_array = is_emission ? spec->sigma_ems : spec->sigma_abs;
    half_fwhm_sq = (fwhm_nm / 2.0) * (fwhm_nm / 2.0);

    for (i = 0; i < spec->num_points; i++) {
        lambda = spec->wavelengths[i] * 1e9;  /* Convert to nm for computation */
        delta  = (lambda - lambda_peak) * (lambda - lambda_peak);
        /* Lorentzian: sigma_peak * (FWHM/2)^2 / (delta + (FWHM/2)^2) */
        target_array[i] = sigma_peak * half_fwhm_sq / (delta + half_fwhm_sq);
    }

    return 0;
}

/*===========================================================================
 * L4: McCumber Spectrum Conversion
 *
 * Applies the McCumber relation wavelength-by-wavelength to convert
 * an absorption cross-section spectrum to an emission spectrum.
 *
 * sigma_ems(lambda_i) = sigma_abs(lambda_i)
 *   * exp((epsilon - h*c/lambda_i) / (k_B * T))
 *===========================================================================*/

int oa_cs_mccumber_convert(const OACrossSectionSpectrum* abs_spec,
    OACrossSectionSpectrum* ems_spec, double epsilon, double T)
{
    int i;

    if (!abs_spec || !ems_spec) return -1;
    if (abs_spec->num_points != ems_spec->num_points) return -1;
    if (T <= 0.0) T = OA_T0;

    for (i = 0; i < abs_spec->num_points; i++) {
        if (abs_spec->sigma_abs[i] <= 0.0) {
            ems_spec->sigma_ems[i] = 0.0;
        } else {
            ems_spec->sigma_ems[i] = oa_mccumber_ems_cs(
                abs_spec->sigma_abs[i],
                abs_spec->wavelengths[i],
                epsilon, T);
        }
        /* Copy absorption data as well */
        ems_spec->sigma_abs[i] = abs_spec->sigma_abs[i];
    }

    return 0;
}

/*===========================================================================
 * L2: Cross-Section Lookup by Linear Interpolation
 *===========================================================================*/

double oa_cs_lookup(const OACrossSectionSpectrum* spec, double wavelength)
{
    int i, idx_low;
    double frac;

    if (!spec || spec->num_points < 2) return 0.0;

    /* Out of range: return endpoint value */
    if (wavelength <= spec->wavelengths[0])
        return spec->sigma_abs[0];  /* or sigma_ems - caller chooses array */
    if (wavelength >= spec->wavelengths[spec->num_points - 1])
        return spec->sigma_abs[spec->num_points - 1];

    /* Find interval */
    idx_low = 0;
    for (i = 0; i < spec->num_points - 1; i++) {
        if (wavelength >= spec->wavelengths[i]
            && wavelength <= spec->wavelengths[i + 1]) {
            idx_low = i;
            break;
        }
    }

    frac = (wavelength - spec->wavelengths[idx_low])
         / (spec->wavelengths[idx_low + 1] - spec->wavelengths[idx_low]);

    return spec->sigma_abs[idx_low]
        + frac * (spec->sigma_abs[idx_low + 1] - spec->sigma_abs[idx_low]);
}
