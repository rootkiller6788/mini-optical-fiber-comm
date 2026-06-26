/**
 * @file photonic_defs.h
 * @brief Core definitions for photonic integrated circuits (L1 - Definitions)
 *
 * Defines fundamental data structures for photonic integration:
 * waveguides, directional couplers, MZI modulators, ring resonators,
 * photodetectors, lasers, AWG multiplexers, and grating couplers.
 *
 * Reference: "Silicon Photonics Design" - Chrostowski & Hochberg (2015)
 *            "Photonics" - Yariv & Yeh (2007)
 *            "Fiber-Optic Communication Systems" - Agrawal (2021)
 *
 * Course Alignment:
 *   Stanford EE247 - Optical Communications & Photonics
 *   ETH 227-0455 - Electromagnetic Waves & Optics
 *   MIT 6.630 - Electromagnetic Waves
 *   Berkeley EE117 - Electromagnetic Fields and Waves
 */

#ifndef PHOTONIC_DEFS_H
#define PHOTONIC_DEFS_H

#include <stddef.h>
#include <stdint.h>
#include <math.h>
#include <complex.h>

#define PHOTONIC_C0         299792458.0
#define PHOTONIC_EPS0       8.8541878128e-12
#define PHOTONIC_MU0        1.25663706212e-6
#define PHOTONIC_H          6.62607015e-34
#define PHOTONIC_Q          1.602176634e-19
#define PHOTONIC_KB         1.380649e-23
#define PHOTONIC_PI         3.141592653589793

static inline double photonic_wavelength_to_frequency(double lambda) {
    return PHOTONIC_C0 / lambda;
}
static inline double photonic_frequency_to_wavelength(double freq) {
    return PHOTONIC_C0 / freq;
}
static inline double photonic_wavelength_to_omega(double lambda) {
    return 2.0 * PHOTONIC_PI * PHOTONIC_C0 / lambda;
}
static inline double photonic_photon_energy_j(double lambda) {
    return PHOTONIC_H * PHOTONIC_C0 / lambda;
}
static inline double photonic_photon_energy_ev(double lambda_m) {
    return PHOTONIC_H * PHOTONIC_C0 / (PHOTONIC_Q * lambda_m);
}

typedef struct {
    double A1, A2, A3;
    double B1, B2, B3;
    double thermo_optic;
} photonic_material_t;

#define PHOTONIC_SI_N_1550NM       3.4777
#define PHOTONIC_SI_DN_DT          1.86e-4
#define PHOTONIC_SI_BANDGAP_EV     1.12
#define PHOTONIC_SI_TWO_PHOTON     0.7e-12
#define PHOTONIC_SI_KERR_N2        4.5e-18
#define PHOTONIC_SIO2_N_1550NM     1.4440
#define PHOTONIC_SIO2_DN_DT        1.0e-5
#define PHOTONIC_SIN_N_1550NM      1.9963
#define PHOTONIC_SIN_DN_DT         2.5e-5
#define PHOTONIC_INP_N_1550NM      3.1670
#define PHOTONIC_INP_BANDGAP_EV    1.344
#define PHOTONIC_LN_N_1550NM       2.2112
#define PHOTONIC_LN_R33_PM_V       30.8

typedef enum {
    PHOTONIC_WG_STRIP      = 0,
    PHOTONIC_WG_RIDGE      = 1,
    PHOTONIC_WG_SLOT       = 2,
    PHOTONIC_WG_DIFFUSED   = 3,
    PHOTONIC_WG_BURIED     = 4,
    PHOTONIC_WG_PHOTONIC_CRYSTAL = 5
} photonic_wg_type_t;

typedef enum {
    PHOTONIC_POL_TE = 0,
    PHOTONIC_POL_TM = 1
} photonic_polarization_t;

typedef struct {
    double n_eff, n_g, beta, confinement, a_eff;
    double loss_db_cm, neff_thermal, dndw;
    photonic_polarization_t pol;
} photonic_mode_t;

typedef struct {
    photonic_wg_type_t type;
    double width, height, slab_height, length, bend_radius;
    double sidewall_angle_deg, sidewall_rms_nm;
    double core_index, clad_index, box_index, substrate_index;
    photonic_mode_t te_mode, tm_mode;
    uint32_t n_modes;
} photonic_waveguide_t;

typedef struct {
    double gap, coupling_length, kappa, L_c;
    double excess_loss_db, directivity_db;
    double n_even, n_odd;
    photonic_waveguide_t *wg1, *wg2;
    photonic_polarization_t pol;
} photonic_directional_coupler_t;

typedef struct {
    int n_inputs, n_outputs;
    double width, length, excess_loss_db, imbalance_db;
    double phase_error_deg, wg_width, core_index;
} photonic_mmi_t;

typedef struct {
    double arm_length, arm_delta_L, vpi_L;
    double insertion_loss_db, extinction_ratio_db;
    double bandwidth_ghz, phase_error_deg, fsk_modulation_ghz;
    double r_coeff_pm_V, electrode_gap_m;
    photonic_waveguide_t *wg_arm1, *wg_arm2;
} photonic_mzi_t;

typedef struct {
    double radius, coupling_gap, self_coupling, cross_coupling;
    double roundtrip_loss_db, fsr_hz, fsr_nm;
    double resonance_wl, fwhm_nm, q_factor, finesse;
    double extinction_db, group_index;
    uint32_t azimuthal_order;
    photonic_waveguide_t *ring_wg, *bus_wg;
} photonic_ring_resonator_t;

typedef enum {
    PHOTONIC_PD_PIN   = 0,
    PHOTONIC_PD_APD   = 1,
    PHOTONIC_PD_MSM   = 2,
    PHOTONIC_PD_WG_GE = 3,
    PHOTONIC_PD_UTC   = 4
} photonic_pd_type_t;

typedef struct {
    photonic_pd_type_t type;
    double responsivity_a_w, quantum_efficiency;
    double dark_current_na, bandwidth_ghz, capacitance_ff;
    double nef, saturation_power_dbm, coupling_loss_db;
    double bias_voltage_v;
    double wavelength_min_nm, wavelength_max_nm;
    double active_area_um2, apd_gain, apd_excess_noise;
} photonic_pd_t;

typedef enum {
    PHOTONIC_LASER_DFB   = 0,
    PHOTONIC_LASER_DBR   = 1,
    PHOTONIC_LASER_VCSEL = 2,
    PHOTONIC_LASER_FP    = 3,
    PHOTONIC_LASER_ECL   = 4,
    PHOTONIC_LASER_MRR   = 5,
    PHOTONIC_LASER_QDOT  = 6
} photonic_laser_type_t;

typedef struct {
    photonic_laser_type_t type;
    double wavelength_nm, output_power_dbm;
    double threshold_current_ma, slope_efficiency_w_a;
    double smsr_db, linewidth_khz, rin_db_hz;
    double henry_factor, active_volume_um3;
    double mirror_loss_cm, internal_loss_cm;
    double confinement_factor, group_index;
    double cavity_length_um, grating_kappa_cm;
    double temperature_tuning_nm_K, current_tuning_nm_ma;
} photonic_laser_t;

typedef struct {
    uint32_t n_channels;
    double channel_spacing_nm, center_wavelength_nm, fsr_nm;
    double insertion_loss_db, crosstalk_db, non_uniformity_db;
    double passband_3db_nm, delta_L_um;
    uint32_t grating_order, n_array_wgs;
    double roland_radius_um, slab_index, array_index;
    double array_pitch_um, output_pitch_um;
    double polarization_shift_nm, temp_sensitivity_nm_K;
} photonic_awg_t;

typedef struct {
    double grating_period_nm, fill_factor, etch_depth_nm;
    double fiber_angle_deg, peak_coupling_db, bandwidth_1db_nm;
    double center_wavelength_nm, back_reflection_db;
    double polarization_dependent_loss_db;
    int diffraction_order;
    photonic_polarization_t target_pol;
    double wg_width_nm;
} photonic_grating_coupler_t;

typedef struct {
    double length_um, phase_per_watt_rad, p_pi_w;
    double response_time_us, thermal_crosstalk_db, resistance_ohm;
} photonic_thermo_optic_shifter_t;

typedef struct {
    double attenuation_range_db, insertion_loss_db;
    double bandwidth_ghz, pdl_db;
} photonic_voa_t;

typedef enum {
    PHOTONIC_COMP_WG          = 0,
    PHOTONIC_COMP_COUPLER     = 1,
    PHOTONIC_COMP_MMI         = 2,
    PHOTONIC_COMP_MZI         = 3,
    PHOTONIC_COMP_RING        = 4,
    PHOTONIC_COMP_PD          = 5,
    PHOTONIC_COMP_LASER       = 6,
    PHOTONIC_COMP_AWG         = 7,
    PHOTONIC_COMP_GC          = 8,
    PHOTONIC_COMP_PHASE_SH    = 9,
    PHOTONIC_COMP_VOA         = 10,
    PHOTONIC_COMP_ISOLATOR    = 11,
    PHOTONIC_COMP_MODULATOR   = 12,
    PHOTONIC_COMP_SPLITTER    = 13,
    PHOTONIC_COMP_WDM_FILTER  = 14,
    PHOTONIC_COMP_EDGE_COUPLER = 15
} photonic_component_type_t;

typedef struct photonic_component_s {
    uint32_t id;
    photonic_component_type_t comp_type;
    char name[64];
    void *spec;
    uint32_t n_input_ports, n_output_ports, n_electrical_ports;
    struct photonic_component_s **connections;
    int *connected_to;
} photonic_component_t;

typedef struct {
    char design_name[128];
    char foundry[64];
    char pdk_version[32];
    double die_area_mm2;
    uint32_t n_components, n_optical_io, n_electrical_io;
    photonic_component_t **components;
    double operating_wavelength_nm, wavelength_range_nm;
    double target_temperature_c;
} photonic_pic_t;

static inline double photonic_neff_from_beta(double beta, double lambda) {
    return beta * lambda / (2.0 * PHOTONIC_PI);
}
static inline double photonic_beta_from_neff(double neff, double lambda) {
    return 2.0 * PHOTONIC_PI * neff / lambda;
}
static inline double photonic_v_parameter_slab(double half_width, double n_core,
                                                double n_clad, double lambda) {
    return (2.0 * PHOTONIC_PI / lambda) * half_width
           * sqrt(n_core * n_core - n_clad * n_clad);
}
static inline double photonic_v_parameter_fiber(double core_radius, double na, double lambda) {
    return (2.0 * PHOTONIC_PI / lambda) * core_radius * na;
}
static inline double photonic_numerical_aperture(double n_core, double n_clad) {
    return sqrt(n_core * n_core - n_clad * n_clad);
}
static inline double photonic_critical_angle_rad(double n_core, double n_clad) {
    if (n_core <= n_clad) return 0.0;
    return asin(n_clad / n_core);
}
static inline double photonic_group_velocity(double ng) {
    return PHOTONIC_C0 / ng;
}
static inline double photonic_group_delay(double length, double ng) {
    return length * ng / PHOTONIC_C0;
}
static inline double photonic_gvd_beta2(double lambda, double d2neff_dlambda2) {
    double l3 = lambda * lambda * lambda;
    return -l3 / (2.0 * PHOTONIC_PI * PHOTONIC_C0 * PHOTONIC_C0) * d2neff_dlambda2;
}
static inline double photonic_dispersion_D(double beta2, double lambda) {
    return -2.0 * PHOTONIC_PI * PHOTONIC_C0 * beta2 / (lambda * lambda);
}
static inline double photonic_beer_lambert(double p_in, double alpha, double L) {
    return p_in * exp(-alpha * L);
}
static inline double photonic_loss_linear_to_db_cm(double alpha_linear) {
    return 4.342944819 * alpha_linear * 0.01;
}
static inline double photonic_loss_db_cm_to_linear(double alpha_db_cm) {
    return alpha_db_cm / (4.342944819 * 0.01);
}
static inline double photonic_link_budget(double p_tx_dbm, double g_tx_db,
                                           double losses_db, double g_rx_db) {
    return p_tx_dbm + g_tx_db - losses_db + g_rx_db;
}

/* Power conversion: declared here, defined in photonic_defs.c */
double photonic_dbm_to_watts(double dbm);
double photonic_watts_to_dbm(double watts);

/* Inverse complementary error function */
double photonic_erfc_inv(double y);

/* Laser and detector initialization helpers */
void photonic_waveguide_init_soi(photonic_waveguide_t *wg, double width_nm,
                                  double height_nm, double length_m);
void photonic_pd_init_wg_ge(photonic_pd_t *pd);
void photonic_laser_init_dfb_1550(photonic_laser_t *laser);

/* Laser threshold carrier density estimation */
double photonic_laser_threshold_carrier_density(photonic_laser_t *laser);

/* Photodetector noise models */
double photonic_pd_shot_noise(photonic_pd_t *pd, double optical_power_w, double bandwidth_hz);
double photonic_pd_thermal_noise(double temperature_k, double bandwidth_hz,
                                  double load_resistance_ohm);
double photonic_pd_snr(photonic_pd_t *pd, double optical_power_w,
                        double bandwidth_hz, double temperature_k,
                        double load_resistance_ohm, double rin_db_hz);

/* Sellmeier material functions */
photonic_material_t photonic_material_fused_silica(void);
double photonic_sellmeier_index(photonic_material_t *mat, double lambda_um);
double photonic_sellmeier_group_index(photonic_material_t *mat, double lambda_um);

/* Scattering loss and bend radius estimation */
double photonic_sidewall_scatter_loss(double width, double n_core, double n_clad,
                                       double sigma_rms_nm, double lambda);
double photonic_min_bend_radius_for_loss(double neff, double n_clad, double lambda,
                                          double max_loss_db_per_90deg);

/* L7: Application types and functions */
typedef struct {
    double wavelengths_nm[4];
    double tx_power_dbm;
    double rx_sensitivity_dbm_OMA;
    double link_budget_db;
    double fiber_length_km;
    double fiber_loss_db_per_km;
} photonic_cwdm4_spec_t;

typedef struct {
    double lo_power_dbm;
    double signal_power_dbm;
    double pd_responsivity;
    double pd_dark_current_na;
    double bandwidth_ghz;
    double temperature_k;
    double load_resistance_ohm;
} photonic_coherent_rx_t;

typedef struct {
    int n_elements;
    double spacing_um;
    double wavelength_nm;
    double phase_step_rad;
    double element_width_um;
} photonic_opa_t;

void photonic_cwdm4_spec_init(photonic_cwdm4_spec_t *spec);
void photonic_cwdm4_mzi_mux_design(photonic_cwdm4_spec_t *spec, double n_eff, double n_g,
                                    double spacing_nm, double *delta_L_out);
double photonic_cwdm4_osnr(double p_sig_dbm, double n_sp, double gain_linear,
                            double noise_bandwidth_hz);
void photonic_coherent_rx_init(photonic_coherent_rx_t *rx);
double photonic_coherent_rx_snr_shot(photonic_coherent_rx_t *rx);
double photonic_coherent_rx_ber_qpsk(photonic_coherent_rx_t *rx);
void photonic_opa_init(photonic_opa_t *opa, int n_elements);
double photonic_opa_steering_angle(photonic_opa_t *opa);
double photonic_opa_array_factor(photonic_opa_t *opa, double theta_rad);
double photonic_opa_beam_width(photonic_opa_t *opa, double theta_steer_rad);
double photonic_opa_max_steering_angle(photonic_opa_t *opa);
double photonic_wdm_crosstalk_penalty(int n_channels, double xt_per_ch_db);
double photonic_required_osnr_db(int modulation_order, double ber_target);
double photonic_bayesian_yield(int n_pass, int n_total,
                                double prior_alpha, double prior_beta);

#endif /* PHOTONIC_DEFS_H */