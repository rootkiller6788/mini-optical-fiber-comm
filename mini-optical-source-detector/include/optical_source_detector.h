#ifndef OPTICAL_SOURCE_DETECTOR_H
#define OPTICAL_SOURCE_DETECTOR_H
#include <stddef.h>
#include <stdint.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    OSD_SOURCE_LED_SLED=0,OSD_SOURCE_LED_ELED=1,OSD_SOURCE_LED_SLD=2,
    OSD_SOURCE_LD_FP=10,OSD_SOURCE_LD_DFB=11,OSD_SOURCE_LD_DBR=12,
    OSD_SOURCE_LD_VCSEL=13,OSD_SOURCE_LD_ECL=14,
    OSD_SOURCE_LD_QDOT=20,OSD_SOURCE_LD_QCL=21,
    OSD_SOURCE_LD_RSOA=30,OSD_SOURCE_LD_MODE_LOCKED=31
} osd_source_type_t;

typedef enum {
    OSD_DETECTOR_PIN_SI=0,OSD_DETECTOR_PIN_GE=1,OSD_DETECTOR_PIN_INGAAS=2,
    OSD_DETECTOR_APD_SI=10,OSD_DETECTOR_APD_GE=11,OSD_DETECTOR_APD_INGAAS=12,
    OSD_DETECTOR_APD_SAGCM=13,OSD_DETECTOR_MSM=20,OSD_DETECTOR_WAVEGUIDE=21
} osd_detector_type_t;

typedef enum {
    OSD_MATERIAL_GAAS=0,OSD_MATERIAL_ALGAAS=1,OSD_MATERIAL_INP=2,
    OSD_MATERIAL_INGAAS=3,OSD_MATERIAL_INGAASP=4,OSD_MATERIAL_GAINNAS=5,
    OSD_MATERIAL_GAN=6,OSD_MATERIAL_INGAN=7,OSD_MATERIAL_SI=8,OSD_MATERIAL_GE=9
} osd_material_t;

typedef enum {
    OSD_MODULATION_OOK_NRZ=0,OSD_MODULATION_OOK_RZ=1,
    OSD_MODULATION_PAM4=2,OSD_MODULATION_PAM8=3,
    OSD_MODULATION_QPSK=10,OSD_MODULATION_DP_QPSK=11,
    OSD_MODULATION_16QAM=12,OSD_MODULATION_64QAM=13,OSD_MODULATION_DMT=20
} osd_modulation_format_t;

typedef enum {
    OSD_BIAS_CONSTANT_CURRENT=0,OSD_BIAS_CONSTANT_POWER=1,
    OSD_BIAS_CONSTANT_EXTINCTION=2,OSD_BIAS_TEMPERATURE_COMP=3
} osd_bias_mode_t;

typedef struct {
    osd_source_type_t type;osd_material_t material;
    double wavelength_nm,cavity_length_um,active_width_um,active_thickness_um;
    double r1,r2,confinement_factor,internal_loss_cm;
    double gain_coefficient_cm,transparency_density,gain_suppression_cm3;
    double recombination_a,recombination_b,recombination_c;
    double carrier_lifetime_ns,photon_lifetime_ps;
    double threshold_current_ma,threshold_gain_cm;
    double slope_efficiency_w_a,internal_quantum_eff,differential_quantum_eff;
    double linewidth_mhz,side_mode_suppression_db,mode_spacing_nm;
    int num_longitudinal_modes; double rin_db_hz,rin_peak_freq_ghz,spontaneous_factor;
    double t0_kelvin,temp_coefficient_nm_k,thermal_resistance_k_w,junction_temp_max_c;
    double modulation_bw_ghz,relaxation_freq_ghz,chirp_factor;
    double bias_current_ma,bias_above_threshold,output_power_mw;
    double forward_voltage_v,wall_plug_efficiency;
} osd_laser_diode_t;

typedef struct {
    osd_source_type_t type;osd_material_t material;
    double wavelength_nm,spectral_width_nm,output_power_mw,forward_voltage_v;
    double bias_current_ma,modulation_bw_mhz,rise_time_ns,carrier_lifetime_ns;
    double temp_coeff_db_per_c,coupling_efficiency,launched_power_dbm,wall_plug_efficiency;
    double series_resistance_ohm,junction_capacitance_pf;
} osd_led_t;

typedef struct {
    osd_detector_type_t type;osd_material_t material;
    double wavelength_min_nm,wavelength_max_nm,responsivity_a_w,quantum_efficiency;
    double active_diameter_um,depletion_width_um,reverse_bias_v;
    double dark_current_na,dark_current_bulk_na,dark_current_surface_na;
    double junction_capacitance_pf,series_resistance_ohm,load_resistance_ohm;
    double bandwidth_3db_ghz,bandwidth_rc_ghz,bandwidth_transit_ghz;
    double neep_w_per_sqrt_hz,detectivity_cm_sqrt_hz_w;
    double saturation_power_dbm,linearity_range_db,breakdown_voltage_v;
} osd_pin_detector_t;

typedef struct {
    osd_detector_type_t type;osd_material_t material;
    double wavelength_min_nm,wavelength_max_nm,responsivity_m1_a_w,quantum_efficiency;
    double gain_m,gain_max,gain_optimal,excess_noise_factor,k_eff;
    double active_diameter_um,depletion_width_um,multiplication_width_um;
    double reverse_bias_v,breakdown_voltage_v,gain_voltage_coeff;
    double dark_current_total_na,dark_current_surface_na,dark_current_bulk_na;
    double junction_capacitance_pf,series_resistance_ohm,load_resistance_ohm,bandwidth_3db_ghz,gain_bandwidth_product_ghz;
    double neep_w_per_sqrt_hz,saturation_power_dbm;
    double temp_coeff_br_v_per_c,temp_coeff_gain_percent;
} osd_apd_t;

typedef struct {
    double optical_power_dbm,optical_power_w,primary_photocurrent_a;
    double responsivity_a_w,dark_current_a,multiplication_gain,excess_noise_factor;
    double shot_noise_a2_hz,thermal_noise_a2_hz,dark_noise_a2_hz,tia_noise_a2_hz;
    double total_noise_a2_hz,bandwidth_hz,rms_noise_current_a,rms_noise_power_w;
    double tia_transimpedance_ohm,tia_input_noise_v_per_sqrt_hz;
    double snr_electrical_db,snr_optical_db,neep_w_per_sqrt_hz,sensitivity_dbm;
} osd_noise_model_t;

typedef struct {
    double tx_power_dbm,tx_wavelength_nm,tx_spectral_width_nm;
    double tx_extinction_ratio_db,tx_rise_time_ps,fiber_length_km,fiber_attenuation_db_km;
    double fiber_dispersion_ps_nm_km,fiber_dispersion_slope_ps_nm2_km;
    double connector_loss_db,splice_loss_db,splitter_loss_db,total_passive_loss_db;
    double rx_sensitivity_dbm,rx_overload_dbm,rx_rise_time_ps;
    double dispersion_penalty_db,extinction_penalty_db,modal_noise_penalty_db;
    double chirp_penalty_db,isi_penalty_db,crosstalk_penalty_db;
    double aging_margin_db,repair_margin_db;
    double total_loss_db,total_penalty_db,received_power_dbm;
    double power_margin_db,system_rise_time_ps,max_bitrate_gbps;
    int link_feasible;
} osd_link_budget_t;

typedef struct {
    osd_modulation_format_t format;
    double bitrate_gbps,bit_period_ps,power_high_mw,power_low_mw,avg_power_mw;
    double extinction_ratio_db,modulation_current_ma,bias_current_ma;
    double eye_height,eye_width,eye_amplitude_mw,rms_jitter_ps,peak_jitter_ps;
    double mu1,mu0,sigma1,sigma0,q_factor,ber;
} osd_modulation_t;

typedef struct {
    osd_source_type_t source_type;osd_laser_diode_t laser;
    double tx_output_power_dbm_target,tx_eye_mask_margin_db;
    int tx_enable,tx_fault;osd_detector_type_t detector_type;
    osd_pin_detector_t pin;osd_apd_t apd;
    double rx_sensitivity_target_dbm;int rx_los;double rx_power_dbm;
    osd_modulation_t modulation;osd_modulation_format_t format;double bitrate_gbps;
    double temperature_c,vcc_v,tx_bias_ma,tx_power_dbm,rx_power_measured_dbm;
    int is_tunable;double tuning_range_min_nm,tuning_range_max_nm;
    int channel_count;double channel_spacing_ghz;
    double power_consumption_w,tx_power_w,rx_power_w;
} osd_transceiver_t;

int osd_laser_init(osd_laser_diode_t*,osd_source_type_t,double);
int osd_led_init(osd_led_t*,osd_source_type_t,double);
double osd_laser_threshold_current(const osd_laser_diode_t*);
double osd_laser_output_power(const osd_laser_diode_t*,double);
double osd_laser_slope_efficiency(const osd_laser_diode_t*);
double osd_laser_mirror_loss(double,double,double);
double osd_laser_linewidth(const osd_laser_diode_t*);
double osd_laser_rin(const osd_laser_diode_t*,double);
double osd_laser_relaxation_freq(const osd_laser_diode_t*);
double osd_laser_modulation_response(const osd_laser_diode_t*,double);
double osd_laser_chirp_factor(const osd_laser_diode_t*,double);
double osd_led_output_power(const osd_led_t*,double);
double osd_led_modulation_bw(const osd_led_t*);
double osd_laser_threshold_vs_temp(const osd_laser_diode_t*,double);
double osd_laser_wavelength_vs_temp(const osd_laser_diode_t*,double);
int osd_pin_init(osd_pin_detector_t*,osd_detector_type_t,double);
int osd_apd_init(osd_apd_t*,osd_detector_type_t,double);
double osd_responsivity(double,double);
double osd_quantum_efficiency(double,double);
double osd_photocurrent(double,double);
double osd_pin_bandwidth_rc(double,double);
double osd_pin_bandwidth_transit(double,double);
double osd_pin_bandwidth_total(const osd_pin_detector_t*);
double osd_apd_gain_miller(double,double,double);
double osd_apd_excess_noise(double,double);
double osd_apd_optimal_gain(double,double,double,double);
double osd_apd_dark_current(double,double,double);
double osd_detector_nep(double,double);
double osd_detectivity(double,double,double);
void osd_noise_model_init(osd_noise_model_t*,double,double,double,double,double,double,double,double);
double osd_shot_noise_psd(double,double,double,double);
double osd_thermal_noise_psd(double,double);
double osd_total_noise_rms(const osd_noise_model_t*);
double osd_electrical_snr(const osd_noise_model_t*);
double osd_receiver_sensitivity(const osd_noise_model_t*,double);
double osd_osnr(const osd_noise_model_t*);
void osd_modulation_init(osd_modulation_t*,osd_modulation_format_t,double,double,double);
double osd_extinction_ratio_db(double,double);
double osd_modulation_current(double,double,double);
double osd_extinction_penalty_db(double);
double osd_eye_height(double,double,double,double);
double osd_eye_width(double,double);
double osd_q_factor(double,double,double,double);
double osd_ber_from_q(double);
double osd_q_from_ber(double);
double osd_dispersion_penalty_db(double,double,double,double);
double osd_chirp_penalty_db(double,double,double,double);
void osd_link_budget_init(osd_link_budget_t*);
double osd_link_total_loss(const osd_link_budget_t*);
double osd_received_power(const osd_link_budget_t*);
double osd_link_total_penalty(const osd_link_budget_t*);
double osd_link_power_margin(const osd_link_budget_t*);
int osd_link_is_feasible(const osd_link_budget_t*);
double osd_system_rise_time(double,double,double);
double osd_max_bitrate_nrz(double);
double osd_fiber_dispersion_broadening(double,double,double);
double osd_pmd_broadening(double,double);
void osd_transceiver_init(osd_transceiver_t*);
double osd_transceiver_power(const osd_transceiver_t*);
int osd_transceiver_link_check(const osd_transceiver_t*,const osd_link_budget_t*);
double osd_transceiver_ber_estimate(const osd_transceiver_t*);
double osd_apc_bias_current(double,double,double);
double osd_temp_compensated_bias(double,double,double);
double osd_planck_einstein_energy_ev(double);
double osd_photon_energy_j(double);
#ifdef __cplusplus
}
#endif
#endif
