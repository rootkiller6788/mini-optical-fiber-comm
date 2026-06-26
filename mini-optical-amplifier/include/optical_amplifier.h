/**
 * @file optical_amplifier.h
 * @brief Core definitions for optical fiber amplifiers
 *
 * References:
 *   - Agrawal, "Fiber-Optic Communication Systems", 5th ed. (2021), Ch. 4, 6, 7
 *   - Desurvire, "Erbium-Doped Fiber Amplifiers" (1994)
 *   - Giles & Desurvire, "Modeling Erbium-Doped Fiber Amplifiers",
 *     J. Lightwave Technol., vol. 9, no. 2, pp. 271-283, 1991
 *   - Islam, "Raman Amplifiers for Telecommunications", IEEE JSTQE, 2002
 *
 * Knowledge coverage:
 *   L1 - Definitions: Gain, Noise Figure, ASE, Saturation, Population Inversion
 *   L2 - Core Concepts: Amplifier types, pumping schemes, noise models
 *   L4 - Fundamental Laws: Quantum NF limit, Einstein coefficients, McCumber
 */

#ifndef OPTICAL_AMPLIFIER_H
#define OPTICAL_AMPLIFIER_H

#include <stddef.h>
#include <math.h>

#ifdef __cplusplus
extern "C" {
#endif

/*===========================================================================
 * L1: Core Physical Constants
 *===========================================================================*/

#define OA_H_PLANCK      6.62607015e-34  /* Planck constant (J*s) */
#define OA_C_LIGHT       2.99792458e8    /* Speed of light (m/s) */
#define OA_K_BOLTZMANN   1.380649e-23    /* Boltzmann constant (J/K) */
#define OA_E_CHARGE      1.602176634e-19 /* Electron charge (C) */
#define OA_T0            293.15          /* Reference temperature (K) */

/* Quantum-limited noise figure: 3.01 dB.
 * NF_min = 2*n_sp, where n_sp >= 1 for complete inversion.
 * NF_min(dB) = 10*log10(2) = 3.01 dB when n_sp = 1.
 */
#define OA_NF_QUANTUM_LIMIT_DB  3.01

/* 1550 nm band center frequency */
#define OA_FREQ_1550NM  1.93414e14

/* Reference OSNR bandwidth: 0.1 nm = 12.5 GHz at 1550 nm */
#define OA_OSNR_REF_BW_HZ  1.25e10

/*===========================================================================
 * L1: Amplifier Type Classification
 *===========================================================================*/

typedef enum {
    OA_TYPE_EDFA = 0,
    OA_TYPE_RAMAN,
    OA_TYPE_SOA,
    OA_TYPE_PDFA,
    OA_TYPE_TDFA,
    OA_TYPE_BDFA,
    OA_TYPE_HYBRID_EDFA_RAMAN,
    OA_TYPE_PARAMETRIC,
    OA_TYPE_COUNT
} OAAmplifierType;

extern const char* OAAmplifierTypeNames[OA_TYPE_COUNT];

typedef enum {
    OA_PUMP_FORWARD      = 0,
    OA_PUMP_BACKWARD     = 1,
    OA_PUMP_BIDIRECTIONAL = 2
} OAPumpDirection;

typedef enum {
    OA_REGIME_SMALL_SIGNAL = 0,
    OA_REGIME_SATURATED    = 1,
    OA_REGIME_DEEP_SATURATION = 2
} OARegime;

/*===========================================================================
 * L1: Material Parameter Structure
 *
 * Reference: Miniscalco, "Erbium-Doped Glasses for Fiber Amplifiers at
 * 1.5-micron", J. Lightwave Technol., vol. 9, no. 2, pp. 234-250, 1991
 *===========================================================================*/

typedef struct {
    double sigma_abs_peak;
    double sigma_ems_peak;
    double sigma_abs_980;
    double sigma_abs_1480;
    double sigma_ems_1480;
    double sigma_abs_pump;
    double sigma_ems_signal;
    double sigma_abs_signal;
    double tau_radiative;
    double tau_nonradiative;
    double n_ion_density;
    double core_radius;
    double core_na;
    double signal_overlap;
    double pump_overlap;
    double background_loss;
    double mccumber_epsilon;
    double ion_radius;
    double upconversion_coeff;
} OAMaterialParams;

/*===========================================================================
 * L1: Gain Model Structure
 *===========================================================================*/

typedef struct {
    double small_signal_gain_db;
    double small_signal_gain_linear;
    double gain_coefficient;
    double saturation_power_out;
    double saturation_power_in;
    double gain_peak_wavelength;
    double gain_bandwidth_3db;
    double insertion_loss_db;
    int    is_homogeneous;
} OAGainModel;

/*===========================================================================
 * L1: Noise Figure and ASE Structure
 *===========================================================================*/

typedef struct {
    double noise_figure_db;
    double noise_figure_linear;
    double n_sp;
    double ase_psd_per_pol;
    double ase_bandwidth;
    double ase_total_power;
    double sig_ase_beat_var;
    double ase_ase_beat_var;
} OANoiseModel;

/*===========================================================================
 * L1: Operating Point Structure
 *===========================================================================*/

typedef struct {
    double input_power_dbm;
    double input_power_w;
    double signal_wavelength;
    double pump_power_mw;
    double pump_power_w;
    double pump_wavelength;
    double temperature_k;
    int    num_channels;
    OAPumpDirection pump_dir;
    OARegime        regime;
} OAOperPoint;

/*===========================================================================
 * L1: Complete Amplifier State
 *===========================================================================*/

typedef struct {
    OAOperPoint  op;
    OAGainModel  gain;
    OANoiseModel noise;
    double output_power_dbm;
    double output_power_w;
    double pump_residual_mw;
    double power_conv_efficiency;
    double osnr_01nm_db;
    double avg_inversion;
    double fiber_length;
    double gain_tilt_db;
    double pdl_db;
} OAAmplifierState;

/*===========================================================================
 * L2: Wavelength-Dependent Cross-Section Spectrum
 *===========================================================================*/

typedef struct {
    int      num_points;
    double*  wavelengths;
    double*  sigma_abs;
    double*  sigma_ems;
    double   lambda_min;
    double   lambda_max;
    double   lambda_step;
} OACrossSectionSpectrum;

/*===========================================================================
 * L1: Material Initialization API
 *===========================================================================*/

void oa_material_edfa_standard(OAMaterialParams* mp);
void oa_material_edfa_al_silica(OAMaterialParams* mp);
void oa_material_edfa_tellurite(OAMaterialParams* mp);
void oa_material_soa_ingaasp(OAMaterialParams* mp);
void oa_material_raman_silica(OAMaterialParams* mp);

/*===========================================================================
 * L4: Fundamental Law Functions
 *===========================================================================*/

/*
 * McCumber relation: relates emission and absorption cross-sections.
 * sigma_ems(lambda) = sigma_abs(lambda) * exp((epsilon - h*c/lambda)/(k*T))
 *
 * Reference: McCumber, Phys. Rev., vol. 136, no. 4A, pp. A954-A957, 1964
 */
double oa_mccumber_ems_cs(
    double sigma_abs, double wavelength, double epsilon, double T);

/*
 * Einstein A coefficient from radiative lifetime.
 * A_21 = 1 / tau_rad for a simple two-level system.
 */
double oa_einstein_a_coeff(double tau_radiative);

/*
 * Quantum-limited noise figure.
 * NF_linear = 2 * n_sp, where n_sp = N2 / (N2 - N1) >= 1.
 */
double oa_quantum_nf_linear(double n_sp);

/*===========================================================================
 * L1: Conversion and Utility API
 *===========================================================================*/

double oa_linear_to_db(double x);
double oa_db_to_linear(double db);
double oa_wavelength_to_freq(double lambda);
double oa_freq_to_wavelength(double freq);
double oa_photon_energy(double wavelength);
double oa_photon_energy_freq(double freq);

/* Gain definition: G = P_out / P_in */
double oa_gain_linear(double p_in_w, double p_out_w);

/*
 * Small-signal gain (complete inversion approximation):
 * G0 = exp((sigma_ems * N_t * Gamma_s - alpha_bg) * L)
 */
double oa_small_signal_gain_linear_approx(
    const OAMaterialParams* mp, double length, double inversion);

/*
 * Saturation power: P_sat = h*nu*A_eff / (sigma_ems * tau * Gamma)
 * For an effective two-level system with homogeneous broadening.
 */
double oa_saturation_power_calc(
    const OAMaterialParams* mp, double freq, double a_eff);

/* Determine regime from input power relative to saturation power. */
OARegime oa_determine_regime(double p_in_w, double p_sat_w);

/*
 * OSNR computation.
 * OSNR = P_sig / (2 * n_sp * h * nu * (G-1) * B_ref)
 * Reference bandwidth: 0.1 nm = 12.5 GHz at 1550 nm.
 */
double oa_compute_osnr(double p_sig_w, double g_linear,
    double n_sp, double freq_hz, double ref_bw_hz);

/* Power conversion efficiency: PCE = (P_out - P_in) / P_pump */
double oa_pce(double p_in_w, double p_out_w, double p_pump_w);

/* Amplifier type wavelength range */
void oa_wavelength_range(OAAmplifierType type,
    double* lmin_nm, double* lmax_nm);

/* Typical gain and NF ranges */
void oa_typical_gain_range(OAAmplifierType type,
    double* gmin_db, double* gmax_db);
void oa_typical_nf_range(OAAmplifierType type,
    double* nfmin_db, double* nfmax_db);

/* Validate geometric parameters */
int oa_validate_material_params(const OAMaterialParams* mp);

/* Print amplifier state summary */
void oa_print_state(const OAAmplifierState* st);

/*===========================================================================
 * L2: Cross-Section Spectrum API
 *===========================================================================*/

int oa_cs_spectrum_init(OACrossSectionSpectrum* spec,
    double lambda_min, double lambda_max, int num_points);
void oa_cs_spectrum_free(OACrossSectionSpectrum* spec);

/*
 * Fill spectrum using Lorentzian lineshape for homogeneous broadening:
 * g(nu) = (Delta_nu/(2*pi)) / ((nu - nu_0)^2 + (Delta_nu/2)^2)
 */
int oa_cs_fill_lorentzian(OACrossSectionSpectrum* spec,
    double lambda_peak, double sigma_peak,
    double fwhm_nm, int is_emission);

/*
 * Convert absorption spectrum to emission using McCumber relation.
 */
int oa_cs_mccumber_convert(const OACrossSectionSpectrum* abs_spec,
    OACrossSectionSpectrum* ems_spec, double epsilon, double T);

/* Look up cross-section at a wavelength by linear interpolation. */
double oa_cs_lookup(const OACrossSectionSpectrum* spec, double wavelength);

#ifdef __cplusplus
}
#endif

#endif /* OPTICAL_AMPLIFIER_H */
